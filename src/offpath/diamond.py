"""Minimum-volume single-cell force measurements for ideal diamond crystals.

Rows of the fcc primitive basis are (0,1,1), (1,0,1), (1,1,0) in units
of a/2. B is displaced from A by a(1,1,1)/4. All matrices use the
periodic gauge. See docs/diamond.md for the theorem and limitations.
"""

from itertools import permutations, product

import numpy as np

from .aliasing import SourceGrid

FCC = np.ones((3, 3), dtype=int) - np.eye(3, dtype=int)
DUAL = FCC - np.eye(3, dtype=int)  # 2 * inverse of FCC
SWAP = [3, 4, 5, 0, 1, 2]


def operations():
    """Cartesian operation, primitive reciprocal action and B-site translation."""
    for order in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            if np.prod(signs) != 1:
                continue
            o = np.diag(signs) @ np.eye(3, dtype=int)[list(order)]
            yield o, FCC @ o @ DUAL // 2, (o.sum(1) - 1) @ DUAL // 4


def _labels(grid, modulus):
    return grid.numerators // (grid.index // modulus)


def _codes(points, n):
    return (points @ np.array([n * n, n, 1])).astype(int)


class DiamondPlan:
    """Recover the n³ conventional-cell grid from one central difference.

    Use a single species with equal masses, ideal positions and exact diamond
    symmetry. The measured column is for a unit displacement of A along plan.direction.
    """

    def __init__(self, n=2):
        if not isinstance(n, int) or n < 1:
            raise ValueError("n must be a positive integer")
        self.n = n
        self.target = SourceGrid(n * DUAL)
        if n % 3:
            # Conventional reciprocal labels x and z have the same parity.
            matrix = n * np.array([[1, -1, 1], [0, 1, 0], [-1, 0, 1]])
            self.direction = np.ones(3) / np.sqrt(3)
        else:
            # Conventional reciprocal labels x and y coincide modulo three.
            matrix = np.array([[n // 3, -n // 3, 0], [n // 3, 2 * n // 3, 0], [0, 0, n]]) @ DUAL
            self.direction = np.array([np.sqrt(2), 0.0, 1.0]) / np.sqrt(3)
        self.sample = SourceGrid(matrix)
        m = 2 * n
        indices = _codes(_labels(self.target, m), m)
        small = _labels(self.sample, m)
        self.measured = np.searchsorted(indices, _codes(small, m))
        self._actions = []
        self.count = np.zeros(self.target.index, dtype=int)
        for o, r, shift in operations():
            q = small @ r.T % m
            ids = np.searchsorted(indices, _codes(q, m))
            self.count[ids] += 1
            phases = np.exp((-2j * np.pi / m) * ((q @ shift) % m))
            self._actions.append((o, ids, phases))

    def structure(self, lattice_constant, step):
        """Return lattice and Cartesian positions in Å, coset-major with A first.

        Use positive and negative signed steps for the two force calculations.
        A is at the origin before displacement. The cell may be shifted rigidly.
        """
        if not np.isfinite(lattice_constant) or lattice_constant <= 0 or not np.isfinite(step):
            raise ValueError("expected finite lengths and a positive lattice constant")
        h = self.sample.matrix
        sites = self.sample.representatives[:, None, :] + np.array([[0.0] * 3, [0.25] * 3])
        cell = h @ FCC * (lattice_constant / 2)
        xyz = ((sites.reshape(-1, 3) @ np.linalg.inv(h)) % 1) @ cell
        xyz[0] += step * self.direction
        return cell, xyz

    def columns(self, plus, minus, step):
        """Fourier transform a force pair. Returns stiffness columns, before mass scaling.

        Force rows must match structure(). Both inputs must be in the same units.
        The plus structure has displacement +step along the unit direction.
        """
        a, b = np.asarray(plus), np.asarray(minus)
        shape = (2 * self.sample.index, 3)
        if a.shape != shape or b.shape != shape or not np.isfinite(step) or step <= 0:
            raise ValueError("expected one force per atom and a positive displacement")
        if any(x.dtype.kind not in "iuf" or not np.isfinite(x).all() for x in (a, b)):
            raise ValueError("expected finite real forces")
        raw = (b.astype(float) - a.astype(float)).reshape(-1, 6) / (2 * step)
        # Embed one representative per image in a Cartesian grid of spacing a/2.
        # The conventional reciprocal labels are integer triples modulo 2n.
        m = 2 * self.n
        values = np.zeros((m, m, m, 6))
        values[tuple((self.sample.representatives @ FCC % m).T)] = raw
        labels = (_labels(self.sample, m) @ DUAL // 2) % m
        return np.fft.fftn(values, axes=(0, 1, 2))[tuple(labels.T)]

    def decode(self, columns, *, hermitian=True):
        """Expand (sample.index, 6) columns to (target.index, 6, 6) matrices.

        Each output has the units of its input column. For noisy data, inspect
        the pre-projection result and compare predict(result) with the input.
        """
        y = np.asarray(columns, dtype=complex)
        if y.shape != (self.sample.index, 6) or not np.isfinite(y).all():
            raise ValueError("expected one finite six-component column per sampled point")
        first = np.zeros((self.target.index, 6, 3), dtype=complex)
        for o, ids, phases in self._actions:
            rotated = (y.reshape(-1, 2, 3) @ o.T).reshape(-1, 6)
            rotated[:, 3:] *= phases[:, None]
            first[ids] += rotated[:, :, None] * (o @ self.direction)
        first *= (3 / self.count)[:, None, None]
        whole = np.concatenate((first, first[:, SWAP].conj()), axis=2)
        return (whole + whole.conj().swapaxes(1, 2)) / 2 if hermitian else whole

    def predict(self, matrices):
        """Return the sampled column for each directly observed q."""
        d = np.asarray(matrices)
        if d.shape != (self.target.index, 6, 6) or not np.isfinite(d).all():
            raise ValueError("expected a full finite field on the target grid")
        return d[self.measured, :, :3] @ self.direction

    def to_phonopy(self, stiffness, *, symbol, lattice_constant, mass=None):
        """Return a Phonopy model with periodised force constants in eV/Å².

        Supply decode(columns(...)) for forces in eV/Å and shifts in Å.
        No acoustic correction is applied. Values between target points are
        interpolations using Phonopy's image convention.
        """
        from phonopy import Phonopy
        from phonopy.structure.atoms import PhonopyAtoms

        k = np.asarray(stiffness, dtype=complex)
        if k.shape != (self.target.index, 6, 6) or not np.isfinite(k).all():
            raise ValueError("expected finite stiffness matrices on the target grid")
        if not np.allclose(k, k.conj().transpose(0, 2, 1), atol=1e-10, rtol=1e-10):
            raise ValueError("expected Hermitian stiffness matrices")
        if not np.isfinite(lattice_constant) or lattice_constant <= 0:
            raise ValueError("expected a positive finite lattice constant")
        if mass is not None and (not np.isfinite(mass) or mass <= 0):
            raise ValueError("expected a positive finite mass")
        atoms = PhonopyAtoms(
            symbols=[symbol, symbol],
            masses=None if mass is None else [mass, mass],
            cell=FCC * (lattice_constant / 2),
            scaled_positions=[[0.0] * 3, [0.25] * 3],
        )
        ph = Phonopy(atoms, self.target.matrix.T, primitive_matrix=np.eye(3))
        # Two equivalent conventional labels per primitive q in the 2n cube.
        m = 2 * self.n
        t = _labels(self.target, m) @ DUAL // 2
        cube = np.empty((m, m, m, 6, 6), dtype=complex)
        for shift in (0, self.n):
            cube[tuple(((t + shift) % m).T)] = k
        images = np.fft.fftn(cube, axes=(0, 1, 2)) / m**3
        if not np.allclose(images.imag, 0, atol=1e-10):
            raise ValueError("expected conjugate values at opposite points")
        fc = np.empty((2, len(ph.supercell), 3, 3))
        for j, index in enumerate(ph.primitive.p2s_map):
            atoms_j = np.flatnonzero(ph.primitive.s2p_map == index)
            frac = ph.supercell.scaled_positions
            r = np.rint(m * (frac[atoms_j] - frac[index])).astype(int) % m
            blocks = images[tuple(r.T)].real[:, :, 3 * j : 3 * j + 3]
            fc[:, atoms_j] = blocks.reshape(-1, 2, 3, 3).transpose(1, 0, 2, 3)
        ph.force_constants = fc
        return ph
