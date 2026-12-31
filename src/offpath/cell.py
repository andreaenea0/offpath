"""Commensurate witnesses and frozen modes in non-diagonal supercells."""

from dataclasses import dataclass
from itertools import product
from math import gcd
from pathlib import Path

import numpy as np

from .model import signed_frequency
from .search import _check


def grid_order(n):
    """Every wavevector of exact order n, once up to q ↔ −q for real FCs."""
    for r in product(range(n), repeat=3):
        if gcd(n, *r) == 1 and r <= tuple(-x % n for x in r):
            yield tuple(x if x <= n // 2 else x - n for x in r)


def kernel(m, n):
    """Row Hermite basis of the annihilator, plus coset representatives."""
    if len(m) != 3 or n < 1 or gcd(n, *m) != 1:
        raise ValueError("use a reduced 3D vector with a positive denominator")
    x, y, z = m
    f = n // gcd(n, z)
    d = gcd(n, z) // gcd(n, z, y)
    a = n // (f * d)
    e = next(i for i in range(f) if (d * y + i * z) % n == 0)
    b, c = next((i, j) for i in range(d) for j in range(f) if (a * x + i * y + j * z) % n == 0)
    h = np.array([[a, b, c], [0, d, e], [0, 0, f]])
    reps = np.array(list(product(range(a), range(d), range(f))))
    return h, reps


def _shorten(h, cell):
    """Use only unimodular row operations. Preserve right-handedness."""
    for _ in range(80):
        basis = h @ cell
        i, j, k = sorted(range(3), key=lambda i: np.linalg.norm(basis[i]))
        for a, b in [(k, j), (k, i), (j, i)]:
            times = int(np.rint(basis[a] @ basis[b] / (basis[b] @ basis[b])))
            if times and np.linalg.norm(basis[a] - times * basis[b]) < np.linalg.norm(basis[a]):
                h[a] -= times * h[b]
                break
        else:
            break
    return h


@dataclass
class Frozen:
    numerator: tuple[int, int, int]
    index: int
    frequency_thz: float
    matrix: np.ndarray
    lattice: np.ndarray
    symbols: tuple[str, ...]
    sites: np.ndarray
    displacement: np.ndarray

    def write(self, folder):
        """Write Cartesian coordinates in Å. Refuse to overwrite any existing folder."""
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=False)
        species = list(dict.fromkeys(self.symbols))
        order = sorted(range(len(self.symbols)), key=lambda i: species.index(self.symbols[i]))

        def lines(vectors):
            return [" ".join(f"{v:.14f}" for v in vector) for vector in vectors]

        for name, sign in [("plus", 1), ("minus", -1), ("reference", 0)]:
            xyz = self.sites + sign * self.displacement
            text = [
                f"OffPath {name} order {self.index}",
                "1.0",
                *lines(self.lattice),
                " ".join(species),
                " ".join(str(self.symbols.count(x)) for x in species),
                "Cartesian",
                *lines(xyz[order]),
            ]
            (folder / f"POSCAR.{name}").write_text("\n".join(text) + "\n")


def freeze(model, m, n, amplitude=0.05):
    """Construct a real standing wave. Amplitude is the largest atomic shift in Å."""
    s = model.crystal
    if s is None or not np.isfinite(amplitude) or amplitude <= 0:
        raise ValueError("need a 3D crystal and a positive amplitude")
    h, reps = kernel(m, n)
    h = _shorten(h, s.cell)
    lattice = h @ s.cell
    value, v = model.mode(np.array(m) / n)
    mode = v.reshape(-1, 3) / np.sqrt(s.masses[:, None])
    phases = np.exp(2j * np.pi * ((reps @ m) % n) / n)
    displacements = (phases[:, None, None] * mode).real.reshape(-1, 3)
    displacements *= amplitude / np.max(np.linalg.norm(displacements, axis=1))
    frac = (reps[:, None, :] + s.positions).reshape(-1, 3) @ np.linalg.inv(h)
    sites = (frac % 1) @ lattice
    return Frozen(
        tuple(m),
        n,
        float(signed_frequency(value)),
        h,
        lattice,
        s.symbols * n,
        sites,
        displacements,
    )


def smallest_cell(model, tol, *, max_index=10, amplitude=0.05):
    """Numerically enumerate all lower orders before accepting a witness.

    This optimizes index over all modes below the threshold, so the returned
    wavevector may differ from the deepest witness found by adaptive search.
    """
    _check(tol)
    if model.crystal is None or max_index < 1:
        raise ValueError("need a 3D crystal and a positive index limit")
    for n in range(1, max_index + 1):
        nums = list(grid_order(n))
        values = model.lowest(np.array(nums) / n)
        j = values.argmin()
        if values[j] < -(tol**2):
            return freeze(model, nums[j], n, amplitude)
    return None
