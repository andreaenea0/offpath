"""Which NV measurement patches contain a complete neighbouring tetrahedron?

All coordinates are in quarter cells. No physical radius of detectability is assumed.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

from domains import tetra_probabilities

N = (0, 0, 0)
V = (1, 1, 1)
BONDS = tuple(v for v in product((-1, 1), repeat=3) if prod(v) == 1)


def diamond(x):
    return len({a % 2 for a in x}) == 1 and sum(x) % 4 == 3 * (x[0] % 2)


def distance(x, y=V):
    return sum((a - b) ** 2 for a, b in zip(x, y, strict=True))


def neighbours(center):
    sign = 1 - 2 * (center[0] % 2)
    return frozenset(tuple(a + sign * b for a, b in zip(center, v, strict=True)) for v in BONDS)


def patch(radius_squared):
    bound = isqrt(radius_squared)
    box = range(1 - bound, 2 + bound)
    return {
        x
        for x in product(box, repeat=3)
        if diamond(x) and distance(x) <= radius_squared and x not in (N, V)
    }


def intact(sites):
    """Enough to examine centres adjacent to at least one observed site."""
    sites = set(sites)
    centers = {c for x in sites for c in neighbours(x)}
    return {c: neighbours(c) for c in sorted(centers) if neighbours(c) <= sites}


def violation(sign, width):
    """Marginal defect probability for the disjoint-tetrahedron construction."""
    if sign not in (-1, 1) or width < 3 or width % 2 == 0:
        raise ValueError("use a parity sign and an odd integer width >= 3")
    probability = tetra_probabilities(width)[1] / 4
    return (5 - 3 * sign * probability) / 8


def assignments(sign):
    return tuple(s for s in product((-1, 1), repeat=4) if prod(s) == sign)


def check():
    full = patch(24)
    assert Counter(map(distance, full)) == {3: 3, 8: 12, 11: 12, 16: 6, 19: 12, 24: 24}
    for cutoff, counts in [(18, (0, 0)), (19, (0, 9)), (23, (0, 9)), (24, (12, 9))]:
        sites = patch(cutoff)
        centers = intact(sites)
        n = Counter(c[0] % 2 for c in centers)
        print(f"R² <= {cutoff}, sites {len(sites)}, intact A/B centers {n[0]}/{n[1]}")
        assert (n[0], n[1]) == counts
    for c in [(-1, 1, 3), (-2, 0, 2)]:
        print(
            "Center",
            c,
            "vertices",
            sorted(neighbours(c)),
            "radii squared",
            sorted(map(distance, neighbours(c))),
        )
    for s in (-1, 1):
        for omit in range(4):
            triples = {row[:omit] + row[omit + 1 :] for row in assignments(s)}
            assert len(triples) == 8
    for width in [13, 101, 10001]:
        low, high = (violation(s, width) for s in (1, -1))
        print("L", width, "indistinguishable violation fractions", float(low), float(high))
        assert Q(17, 32) < low < Q(5, 8) < high < Q(23, 32)
    assert high - low > Q(187, 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
