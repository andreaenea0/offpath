"""Bound the seven-direction NMR contrast from an average FCC pair correlation.

All decisions use integers and fractions. See docs/pair-nmr.md for the proof.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt

import numpy as np
from dipolar import Ball, tail

RADIUS = 64
GRID = 64
LAMBDA = Q(813, 20000)
INTERCEPT = Q("5.96")
W = 10**9
TRIG_SCALE = 10**8
STRIPES = ((1024, -1), (2, 1), (4, 1))


def rho_floor(p, mixed_upper):
    """Lower bound from an upper bound on the representative mixed-triple fraction."""
    p, mixed_upper = Q(p), Q(mixed_upper)
    if not 0 < p < 1 or not 0 <= mixed_upper <= 1:
        raise ValueError("invalid bulk composition or mixed fraction")
    return 1 - mixed_upper / (3 * p * (1 - p))


def fractional_floor(p, rho):
    """Strict lower bound on (D-D0)/D0, with rounded constants verified in check."""
    p, rho = Q(p), Q(rho)
    if not 0 < p < 1:
        raise ValueError("invalid bulk composition")
    margin = 12 * rho - INTERCEPT
    reference = Q("10.07") if margin >= 0 else Q("10.04")
    return margin * (1 - p) / (p * reference)


def lattice(radius):
    """Integer displacements and down-rounded A, B and dual weights."""
    if not 3 <= radius <= RADIUS:
        raise ValueError(f"use a radius between 3 and {RADIUS}")
    rows = []
    for x in range(-radius, radius + 1):
        for y in range(-radius + (radius + x) % 2, radius + 1, 2):
            left = radius**2 - x * x - y * y
            if left < 0:
                continue
            limit = isqrt(left)
            first = -limit + (limit + 3 * (x % 2) - x - y) % 4
            for z in range(first, limit + 1, 4):
                t = x * x + y * y + z * z
                if not t:
                    continue
                q = x * x * y * y + z * z * (x * x + y * y)
                a = (2 * t * t - 6 * q) * 512 * W
                b = 4 * q * 512 * W
                den = t**5
                dual = (LAMBDA.denominator * a - LAMBDA.numerator * b) // (
                    LAMBDA.denominator * den
                )
                rows.append((x, y, z, a // den, b // den, dual - W * (t == 8)))
    return np.array(rows, dtype=np.int64).T.copy()


def cosine_table(n):
    """Enclose cos(pi j/(2n)) times TRIG_SCALE by integers, using only half-angles."""
    if n < 1 or n & (n - 1):
        raise ValueError("the grid size must be a power of two")

    @lru_cache(None)
    def interval(j):
        if j == 0:
            return TRIG_SCALE, TRIG_SCALE
        if j == n:
            return 0, 0
        if j > 2 * n:
            return interval(4 * n - j)
        if j > n:
            lo, hi = interval(2 * n - j)
            return -hi, -lo
        lo, hi = interval(2 * j)
        return isqrt(TRIG_SCALE * (TRIG_SCALE + lo) // 2), 1 + isqrt(
            TRIG_SCALE * (TRIG_SCALE + hi) // 2
        )

    lows, highs = zip(*(interval(j) for j in range(4 * n)), strict=True)
    table = np.array(lows, dtype=np.int64)
    if np.max(abs(table)) > TRIG_SCALE:
        raise ArithmeticError("table bound exceeded")
    return table, max(b - a for a, b in zip(lows, highs, strict=True))


def symbol(rows, n):
    """Return D, Re F, Im F on the cube, plus rounding and interpolation bounds."""
    xyz, weights = rows[:3], rows[5]
    odd = xyz[0] % 2 == 1
    m = int(np.max(abs(xyz))) // 2 + 1
    size = sum(map(abs, weights.tolist()))
    # After k contractions, each partial sum involves distinct input rows
    # and at most 1 + m + ... + m^(k-1) units of accumulated floor error.
    floors = m * m + m + 1
    if (size + floors) * TRIG_SCALE >= 2**63:
        raise OverflowError("fixed-point product exceeds int64")
    table, width = cosine_table(n)

    def evaluate(cross=False, sine=False):
        select = odd if cross else ~odd
        points = xyz[:, select]
        values = weights[select]
        if sine:
            values = -values * np.sign(points).prod(axis=0)
        coeff = np.zeros((m, m, m), dtype=np.int64)
        np.add.at(coeff, tuple(abs(points) // 2), values)
        angles = (2 * np.arange(m) + int(cross))[:, None] * np.arange(n + 1)
        transform = table[(n - angles if sine else angles) % (4 * n)]
        for _ in range(3):
            coeff = np.moveaxis((coeff @ transform) // TRIG_SCALE, -1, 0).copy()
        return coeff

    grid = (evaluate(), evaluate(True), evaluate(True, True))
    rounding = Q(len(weights) + 3 * floors, W) + Q(6 * width * size, TRIG_SCALE * W)
    curvature = int(abs(weights) @ (xyz**2).sum(axis=0))
    interpolation = Q(curvature, W) * Q(22, 7) ** 2 / (32 * n**2)
    return grid, rounding, interpolation


@dataclass(frozen=True)
class Certificate:
    minimum: Q
    rounding: Q
    interpolation: Q
    omitted: Q
    reference: Ball

    @property
    def intercept(self):
        return self.rounding + self.interpolation + self.omitted - self.minimum


def certificate(rows, radius, n):
    grid, rounding, interpolation = symbol(rows, n)
    scores = []
    for point in combinations_with_replacement(range(n + 1), 3):
        d, real, imag = (int(field[point]) for field in grid)
        scores.append(d - isqrt(real**2 + imag**2) - 1)
    reference = Ball(
        Q(int(rows[5].sum()), W) + 12,
        tail(radius) + Q(rows.shape[1], W),
    )
    return Certificate(Q(min(scores), W), rounding, interpolation, tail(radius), reference)


def stripes(rows, radius):
    """Three balanced stripe textures whose convex hull contains the random moments."""
    x, y, z, a, b, _ = rows
    odd = x % 2
    i = (-x + y + z - odd) // 4
    error = tail(radius) + Q(len(a), W)
    pairs = []
    largest_sum = max(int(a.sum()), int(b.sum()))
    for period, sign in STRIPES:
        if largest_sum * period >= 2**63:
            raise OverflowError("stripe product exceeds int64")
        corr = (period - 4 * np.minimum(i % period, -i % period)) * (sign**odd)
        pairs.append(tuple(Ball(Q(int(col @ corr), W * period), error) for col in (a, b)))
    return pairs


def match(pairs):
    """Barycentric solution of sum p_j F_j = 0 and its FCC correlation."""

    def det(v, w):
        return v[0] * w[1] - v[1] * w[0]

    a, b, c = pairs
    areas = (det(b, c), det(c, a), det(a, b))
    total = areas[0] + areas[1] + areas[2]
    numerator = Ball(Q(0), Q(0))
    for area, (n, _) in zip(areas, STRIPES, strict=True):
        numerator = numerator + area * (1 - Q(2, n))
    return tuple(v / total for v in areas), numerator / total


def check():
    rows = lattice(RADIUS)
    proof = certificate(rows, RADIUS, GRID)
    print("Grid minimum bound", float(proof.minimum))
    print(
        "Rounding, interpolation, tail",
        *map(float, (proof.rounding, proof.interpolation, proof.omitted)),
    )
    print("Intercept upper bound", float(proof.intercept))
    assert proof.intercept < INTERCEPT
    print("Independent reference (units of pC)", proof.reference)
    assert proof.reference.inside("10.04", "10.07")
    for value, floor in [("0.50", "0.0039"), ("0.55", "0.0635"), ("0.60", "0.1230")]:
        shift = fractional_floor("0.5", value)
        print(f"rho >= {value}, fractional contrast shift > {floor}")
        assert shift > Q(floor)
    patterns = stripes(rows, RADIUS)
    for stripe, pair in zip(STRIPES, patterns, strict=True):
        print("Stripe", stripe, *map(str, pair))
    weights, rho = match(patterns)
    print("Exact-match mixture weights", *map(str, weights))
    print("Exact-match rho", rho)
    assert all(v.inside("0.18", "0.43") for v in weights)
    assert rho.inside("0.48099", "0.48588")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
