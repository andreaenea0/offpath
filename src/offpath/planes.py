"""Invert differences of models that agree on two whole reciprocal planes."""

from itertools import product

import numpy as np

from .model import Model
from .sampling import pair_support

CORNERS = tuple((x, y, 0) for x, y in product(range(2), repeat=2))


def plane_nullity(rows):
    """Dimension over the reals of the simultaneous h=0, k=0 kernel.

    One edge per translation connects its projections (y,z) and (x,z) in
    disjoint vertex sets. With one side negated the two families of sums
    form an oriented incidence matrix. The kernel is the graph cycle space.
    """
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    cycles = 0
    for x, y, z in rows:
        a, b = root((0, y, z)), root((1, x, z))
        if a == b:
            cycles += 1
        else:
            parent[a] = b
    return cycles


def _anchors(rows):
    support = set(rows)
    anchors = tuple(
        sorted(
            (x, y, z)
            for x, y, z in support
            if all((x + i, y + j, z) in support for i, j, _ in CORNERS)
        )
    )
    if len(anchors) != plane_nullity(rows):
        raise ValueError("the plane kernel contains cycles beyond complete unit squares")
    if len(anchors) > 1:
        x, y, z = anchors[0]
        if anchors != ((x, y, z), (x, y, z + 1)):
            raise ValueError("expected at most two squares stacked in adjacent layers")
    return anchors


class PlanePlan:
    """Find a correction from one off-plane matrix in the periodic gauge.

    Both models must have the declared support and agree everywhere on
    h=0 and k=0. Only use this solver if those are independent assumptions.
    It checks a geometric sufficient condition and rejects other supports.
    Under this condition every invisible coefficient has gain exactly two
    at point, using Frobenius norms over all mass-weighted blocks and entries.

    The fit projects onto the plane kernel with transpose reciprocity.
    Any additional symmetry and moment constraints must be checked separately.
    """

    point = (0.5, 0.5, 0.25)

    def __init__(self, crystal, radius):
        self.crystal = crystal
        self.anchors = {
            pair: _anchors(rows) for pair, rows in pair_support(crystal, radius).items()
        }

    def fit(self, difference):
        """Return (correction model, Frobenius norm of the unexplained signal).

        Supply D_new(point) - D_reference(point), a Hermitian matrix in THz².
        A resolved layer contributes a real or an imaginary amplitude after
        division by 4 and a known phase. No inversion of a large matrix is needed.
        """
        n = 3 * len(self.crystal.masses)
        y = np.asarray(difference, dtype=complex)
        if (
            y.shape != (n, n)
            or not np.isfinite(y).all()
            or not np.allclose(y, y.conj().T, atol=1e-8, rtol=0)
        ):
            raise ValueError("expected a finite Hermitian matrix at (1/2,1/2,1/4)")
        blocks = {(0, 0, 0): np.zeros((n, n))}
        for (i, j), anchors in self.anchors.items():
            sl = np.s_[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]
            for x0, y0, z0 in anchors:
                phase = (1j) ** ((2 * x0 + 2 * y0 + z0) % 4)
                value = (y[sl] / (4 * phase)).real
                for a, b, _ in CORNERS:
                    t = (x0 + a, y0 + b, z0)
                    if t not in blocks:
                        blocks[t] = np.zeros((n, n))
                    blocks[t][sl] += value if a == b else -value
        # The projector commutes with transpose reciprocity. Average away
        # possible roundoff in the input Hermiticity check.
        c = [(v + blocks[tuple(-x for x in t)].T) / 2 for t, v in blocks.items()]
        model = Model(list(blocks), c, self.crystal)
        return model, float(np.linalg.norm(model.matrices(self.point) - y))
