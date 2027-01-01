"""Simultaneous control of the tetrahedron failure rate and FCC correlation.

The interval proof in docs/domain-pairs.md uses no floating-point decisions.
The large cube side is a sufficient bound. No sample-sized arrays are needed.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import ceil

import dipolar
import dipolar_mimic
import domains
import pair_nmr
from dipolar import Ball

SCALE = 10**6
# Work in the nearly horizontal coordinates (F100, F111 + CANCEL * F100).
BOX = (dipolar_mimic.BOX[0], (Q("-4.3924"), Q("-4.3912")))
BAND = (Q("0.309"), Q("0.378"))
X_BAND = (Q("0.025"), Q("0.443"))


@dataclass(frozen=True)
class Case:
    x_min: Q
    low: Q
    high: Q
    band: tuple[Q, Q]
    use_stripe_left: bool


ALL = Case(BOX[0][0], Q(".30890"), Q(".37830"), BAND, True)
X = Case(Q("-.647"), Q(".02490"), Q(".44330"), X_BAND, False)


def enlarged_box(case=ALL):
    a, b = domains.RATE
    rates = a, b + dipolar.CANCEL * a
    box = ((case.x_min, BOX[0][1]), BOX[1])
    return tuple(
        (lo - 2 * Q(k, SCALE), hi + 2 * Q(k, SCALE))
        for (lo, hi), k in zip(box, rates, strict=True)
    )


@dataclass(frozen=True)
class Projection:
    weights: tuple[Ball, ...]
    height: Ball


def project(target, vertices, heights):
    """Enclose barycentric coordinates at a planar target and the third coordinate."""

    def det(v, w):
        return v[0] * w[1] - v[1] * w[0]

    x, y = (Ball(u, Q(0)) for u in target)
    a, b, c = [(u - x, v - y) for u, v in vertices]
    areas = (det(b, c), det(c, a), det(a, b))
    total = areas[0] + areas[1] + areas[2]
    numerator = Ball(Q(0), Q(0))
    for area, height in zip(areas, heights, strict=True):
        numerator = numerator + area * height
    return Projection(tuple(area / total for area in areas), numerator / total)


def corners(sums, stripes, case=ALL):
    """The lower triangle depends on the left/right edge. The upper one is fixed."""

    def expand(point):
        return tuple(
            Ball(v.value, v.error + Q(k, SCALE))
            for v, k in zip(point, domains.RATE, strict=True)
        )

    upper = [expand(point) for point in stripes]
    heights = tuple(1 - Q(2, n) for n, _ in pair_nmr.STRIPES)
    xlim, ylim = enlarged_box(case)
    for x, y in product(xlim, ylim):
        target = x, y - dipolar.CANCEL * x
        use_stripe = case.use_stripe_left and x == xlim[0]
        # The fair constant-sign mark has sign correlation one at every offset.
        third = upper[0] if use_stripe else expand(sums.pure)
        height = heights[0] if use_stripe else Q(1)
        lower = [expand(sums.plus), expand(sums.minus), third]
        yield (
            (x, y),
            project(target, lower, (0, 0, height)),
            project(target, upper, heights),
        )


@dataclass(frozen=True)
class Parameters:
    size: int
    rho: Q
    r: Q
    fraction: Q
    height: Q


def parameters(theta, b, case=ALL):
    """Invert the seam equations for a desired fraction theta and band parameter b."""
    theta, b = Q(theta), Q(b)
    if not 0 < theta < 1 or not case.band[0] <= b <= case.band[1]:
        raise ValueError(
            "theta must be strictly between zero and one and b in the selected band"
        )
    size = ceil(SCALE / min(theta, 1 - theta)) | 1
    h, p4, p22 = domains.tetra_probabilities(size)
    rho = -(1 - theta) / 3 + theta * b
    r = rho / h
    fraction = (theta - 5 * (1 - p4) / 8 - 3 * (h - p4) * r / 4 + 3 * p22 * r**2 / 8) / p4
    height = (r + (1 - fraction) / 3) / fraction
    return Parameters(size, rho, r, fraction, height)


def check():
    sums = dipolar.lattice()
    rows = pair_nmr.lattice(pair_nmr.RADIUS)
    stripes = pair_nmr.stripes(rows, pair_nmr.RADIUS)
    assert pair_nmr.STRIPES == ((1024, -1), (2, 1), (4, 1))
    assert dipolar_mimic.envelope(sums)[0].inside(*BOX[0])
    assert sums.bound(dipolar.CANCEL).inside(*BOX[1])
    rates = domains.first_moments(rows, pair_nmr.RADIUS)
    assert all(v < limit for v, limit in zip(rates, domains.RATE, strict=True))

    assert sums.ordered()[0].inside(X.x_min, BOX[0][1])
    # Uniform seam error budget from the proof, valid for L >= SCALE.
    assert 12 / (1 - Q(12, SCALE)) < 13
    assert 12 * Q(7, 4) / (1 - Q(12, SCALE)) < 22
    error = Q(2 * (22 + 13), SCALE)
    for case in (ALL, X):
        print("Band", *map(float, case.band))
        for point, low, high in corners(sums, stripes, case):
            print("Corner", *map(float, point), "heights", low.height, high.height)
            assert all(w.inside("0.005", "1") for w in (*low.weights, *high.weights))
            assert low.height.value + low.height.error < case.low
            assert high.height.value - high.height.error > case.high
        assert case.low < case.band[0] - error and case.band[1] + error < case.high
        limits = tuple(1 / (1 + 3 * b) for b in reversed(case.band))
        print("Zero correlation, theta interval", *limits)
        if case == X:
            assert limits == (Q(1000, 2329), Q(40, 43))
            assert limits[1] - limits[0] > Q(1, 2)
            assert parameters(Q(5, 8), Q(1, 5), case).rho == 0
            rho = case.band[0]
            start = (1 + 3 * rho) / (1 + 3 * case.band[1])
            assert start == Q(1075, 2329)
            assert (1 - start) / 2 == Q(627, 2329)
            print("Fixed rho", rho, "minimax absolute error at least", (1 - start) / 2)
    for rho in [Q("-0.012"), Q(0), Q("0.022")]:
        p = parameters(Q(1, 2), 2 * rho + Q(1, 3))
        print("Half violating, rho", p.rho, "L", p.size, "lambda", float(p.fraction))
        assert p.rho == rho and 0 < p.fraction < 1 and ALL.low < p.height < ALL.high
        assert domains.violation(p.size, p.fraction, p.r) == Q(1, 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
