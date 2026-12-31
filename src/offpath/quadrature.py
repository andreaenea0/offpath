"""Match electronic k points across finite-displacement supercells."""

from collections import Counter
from dataclasses import dataclass
from math import gcd, lcm

import numpy as np

from .aliasing import SourceGrid


@dataclass(frozen=True)
class Quadrature:
    """Rational reduced coordinates and integer weights in a given basis."""

    numerators: tuple[tuple[int, int, int], ...]
    denominator: int
    weights: tuple[int, ...]

    @property
    def points(self):
        return np.array(self.numerators, dtype=float) / self.denominator

    def fold(self, matrix, *, time_reversal=False):
        """Push forward k -> S k. Require complete, equally weighted fibres.

        Only combine opposite k points when electronic time reversal applies.
        The input must be the full primitive sampling, before any reduction.
        """
        grid = matrix if isinstance(matrix, SourceGrid) else SourceGrid(matrix)
        n = self.denominator
        if n <= 0 or len(self.numerators) != len(self.weights) or not self.numerators:
            raise ValueError("invalid primitive quadrature")
        rows = grid.matrix.tolist()
        groups = {}
        for k, w in zip(self.numerators, self.weights, strict=True):
            if len(k) != 3 or any(not isinstance(x, int) or not 0 <= x < n for x in k):
                raise ValueError("expected integer coordinates in the primitive half-open cell")
            if not isinstance(w, int) or w <= 0:
                raise ValueError("expected positive integer weights")
            q = tuple(sum(a * x for a, x in zip(row, k)) % n for row in rows)
            groups.setdefault(q, {})[k] = w
        if sum(map(len, groups.values())) != len(self.numerators):
            raise ValueError("duplicate primitive k points")
        counts = Counter()
        for q, fibre in groups.items():
            if len(fibre) != grid.index or len(set(fibre.values())) != 1:
                raise ValueError("mesh is not a union of equally weighted folding fibres")
            key = min(q, tuple(-x % n for x in q)) if time_reversal else q
            counts[key] += sum(fibre.values())
        return _reduce(counts, n)


def _reduce(counts, n):
    points = sorted(counts)
    scale = gcd(n, *(x for point in points for x in point))
    unit = gcd(*counts.values())
    return Quadrature(
        tuple(tuple(x // scale for x in point) for point in points),
        n // scale,
        tuple(counts[p] // unit for p in points),
    )


def common_mesh(*matrices, max_points=100_000):
    """Smallest unshifted primitive k subgroup folding exactly in every cell.

    S uses rows of the supercell in the primitive basis. The size of the
    generated subgroup can approach the product of the supplied indices.
    This is a compatibility construction. It makes no convergence claim.
    """
    if not matrices:
        raise ValueError("supply at least one supercell")
    grids = [s if isinstance(s, SourceGrid) else SourceGrid(s) for s in matrices]
    n = lcm(*(grid.index for grid in grids))
    group = {(0, 0, 0)}
    for grid in grids:
        step = n // grid.index
        extra = {tuple(x * step for x in row) for row in grid.numerators.tolist()}
        size = len(group) * len(extra) // len(group & extra)
        if size > max_points:
            raise ValueError("joint mesh exceeds max_points")
        # Use one lift of each new coset. In particular a contained grid adds no work.
        combined = set()
        for x, y, z in sorted(extra):
            if (x, y, z) not in combined:
                combined.update(((a + x) % n, (b + y) % n, (c + z) % n) for a, b, c in group)
        group = combined
    return _reduce(dict.fromkeys(group, 1), n)
