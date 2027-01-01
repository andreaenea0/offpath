"""Exact interface correction for finitely dependent isotope fields.

No large simulated specimen or fit. The labels live on an infinite crystal.
See docs/domains.md for the finite-range construction and existence argument.
"""

from fractions import Fraction as Q
from itertools import product
from math import ceil, prod

import dipolar_mimic as dm
import pair_nmr as nm
from dipolar import Ball

# |F_i(L)-F_i| < RATE_i / L in units C/2. Checked in first_moments.
RATE = (160, 800)
SIZE = 20000


def overlap(r, size):
    """Probability that two sites choose the same label, with ties of probability 0."""
    common = prod(max(0, size - abs(int(x))) for x in r)
    return Q(common, 2 * size**3 - common)


def tetra_probabilities(size):
    """Probabilities of pair coincidence, all one label and two pairs of labels."""
    if size < 3:
        raise ValueError("use a cube at least three lattice units wide")
    common = (size - 2) ** 3
    two = size * (size - 2) ** 2
    union = 4 * size**3 - 6 * two + 3 * common
    h = overlap((0, 2, 2), size)
    return h, Q(common, union), 6 * h * Q(two - common, union)


def violation(size, fraction, rho):
    """Fraction and rho refer to the unmasked mixture of marks."""
    h, all_four, pairs = tetra_probabilities(size)
    return (
        5 * (1 - all_four) / 8
        + all_four * fraction
        + 3 * (h - all_four) * rho / 4
        - 3 * pairs * rho**2 / 8
    )


def minimum_size(theta):
    if not 0 < theta < 1:
        raise ValueError("desired violation fraction must be strictly between zero and one")
    return ceil(SIZE / min(theta, 1 - theta)) | 1


def first_moments(rows, radius):
    """Twice the first absolute moments. Integrate |r|^-5 outside disjoint balls."""
    d = Q(6, 7)
    remainder = 2048 * (1 + d / radius) ** 5 * 3 / (2 * d**3 * (radius - d) ** 2)
    span = abs(rows[:3]).sum(axis=0).tolist()
    results = []
    for col in rows[3:5]:
        upper = sum((v + 1) * length for v, length in zip(col.tolist(), span, strict=True))
        results.append(2 * (Q(upper, nm.W) + remainder))
    return results


def interior(rows, radius):
    """Certify the whole enlarged box inside every allowed attenuated triangle."""
    moments = first_moments(rows, radius)
    assert all(x < k for x, k in zip(moments, RATE, strict=True))
    margins = [Q(2 * k, SIZE) for k in RATE]
    cuts = [(lo - m, hi + m) for (lo, hi), m in zip(dm.BOX, margins, strict=True)]
    patterns = [
        tuple(Ball(p.value, p.error + Q(k, 2 * SIZE)) for p, k in zip(pair, RATE, strict=True))
        for pair in nm.stripes(rows, radius)
    ]
    lower = min(
        w.value - w.error
        for target in product(*cuts)
        for w in dm.witness(patterns, target).weights
    )
    return moments, lower


def independent(rows, radius, size):
    """Solve the zero correction problem after applying the exact overlap factors."""
    damped = rows.copy()
    for j, r in enumerate(rows[:3].T):
        c = overlap(r, size)
        for k in (3, 4):
            damped[k, j] = int(rows[k, j]) * c.numerator // c.denominator
    # stripes already charges for one rounding. Add one for the product.
    patterns = [
        tuple(Ball(p.value, p.error + Q(rows.shape[1], nm.W)) for p in pair)
        for pair in nm.stripes(damped, radius)
    ]
    weights, rho = nm.match(patterns)
    return weights, rho * overlap((0, 2, 2), size)


def check():
    radius = nm.RADIUS
    rows = nm.lattice(radius)
    rate, minimum = interior(rows, radius)
    print("Twice the first moments bounded above by", *map(float, rate))
    print("Global barycentric lower bound", float(minimum))
    assert minimum > Q("0.0012")
    for value in ("0.01", "0.5", "0.999"):
        theta = Q(value)
        size = minimum_size(theta)
        seam = 1 - tetra_probabilities(size)[1]
        assert seam < Q(12, size) < min(theta / 2, 1 - theta)
        print(f"theta={theta}, L={size}, seam probability {float(seam):.8g}")
    size = 8193
    weights, rho = independent(rows, radius, size)
    print("Independent reference, L=8193, exact-mixture intervals", *map(str, weights))
    print("Correlation", rho)
    assert all(w.inside("0.17", "0.44") for w in weights)
    assert rho.inside("0.48", "0.49")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
