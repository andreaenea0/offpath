"""Occupation degree and the sixth dipolar moment on a diamond tetrahedron.

All spin traces and subset differences use Python integers and fractions.
Only the conversion to kHz and the comparison with published values are
floating point. See docs/higher-moments.md.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt
from operator import index

import numpy as np
from dipolar import unit

TETRA = ((0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0))
DIRECTIONS = ((1, 0, 0), (1, 1, 0), (1, 1, 1))


def integer_operators(sites, direction):
    """Return (H / b times 8|n|², 2X, 8|n|²) for equal fcc-edge distances."""
    direction = tuple(map(index, direction))
    norm = sum(v**2 for v in direction)
    if not norm or len(direction) != 3:
        raise ValueError("specify a nonzero integer field direction")
    dim = 1 << len(sites)
    h = np.zeros((dim, dim), dtype=object)
    x = np.zeros_like(h)
    for i, j in combinations(range(len(sites)), 2):
        r = [index(a) - index(b) for a, b in zip(sites[i], sites[j], strict=True)]
        if sum(v * v for v in r) != 8:
            raise ValueError("all displacements must be fcc edges")
        dot = sum(v * a for v, a in zip(r, direction, strict=True))
        coupling = 2 * norm - 3 * (dot // 2) ** 2
        for state in range(dim):
            antiparallel = ((state >> i) ^ (state >> j)) & 1
            h[state, state] += coupling * (1 - 2 * antiparallel)
            if antiparallel:
                h[state ^ (1 << i) ^ (1 << j), state] -= coupling
    for i in range(len(sites)):
        for state in range(dim):
            x[state ^ (1 << i), state] = 1
    return h, x, 8 * norm


def traces(sites, direction, order=3):
    """F_2 through F_{2*order} for the occupied subset in units of b."""
    h, x, scale = integer_operators(sites, direction)
    out = []
    for m in range(1, order + 1):
        x = h @ x - x @ h
        out.append(Q(sum(v * v for v in x.flat), len(h) * scale ** (2 * m)))
    return tuple(out)


def weights(sites, direction, order=3):
    """Coefficient of the product of all occupancy indicators on sites."""
    out = [Q(0)] * order
    for size in range(len(sites) + 1):
        sign = (-1) ** (len(sites) - size)
        for subset in combinations(sites, size):
            for j, value in enumerate(traces(subset, direction, order)):
                out[j] += sign * value
    return tuple(out)


def basis(direction):
    """Degree-six symmetric polynomials in the squared direction components."""
    x, y, z = (index(k) ** 2 for k in direction)
    s = x + y + z
    e = x * y + x * z + y * z
    d = x * y * z
    return (s**6, s**4 * e, s**2 * e**2, e**3, s**3 * d, s * e * d, d**2)


def angular_coefficients():
    """Solve the seven-by-seven interpolation problem with exact pivots."""
    rows = []
    for field in DIRECTIONS + ((1, 2, 0), (1, 3, 0), (1, 1, 2), (1, 2, 3)):
        vector = list(map(Q, basis(field)))
        f2, f4, f6 = weights(TETRA, field)
        assert f2 == f4 == 0
        rows.append(vector + [f6 * vector[0]])
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[pivot], rows[i] = rows[i], rows[pivot]
        line = [v / rows[i][i] for v in rows[i]]
        for j, r in enumerate(rows):
            if j != i:
                rows[j] = [v - r[i] * w for v, w in zip(r, line, strict=True)]
        rows[i] = line
    return tuple(r[-1] for r in rows)


def bit(i, j, k):
    """One periodic A-site occupation. Primitive coordinate order is y+z, x+z, x+y."""
    a, b, c = i % 2, j % 2, k % 2
    return (a * b * c + (a + c) * (i // 2) + (a + b) * (j // 2) + (b + c) * (k // 2)) % 2


def enriched_bit(i, j, k):
    """Occupy 40 of 64 A sites without changing either tetrahedral parity."""
    return bit(i, j, k) ^ int((i + j) % 4 == 1)


def depleted_bit(i, j, k):
    """Complement on A alone, keeping B spinless."""
    return 1 - enriched_bit(i, j, k)


def counts(inverted=False, occupation=bit):
    """A-site counts around all B centres of a primitive 4-by-4-by-4 cell."""
    steps = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    sign = -1 if inverted else 1
    histogram = [0] * 5
    for anchor in product(range(4), repeat=3):
        occupied = sum(
            occupation(*(sign * (a + s) for a, s in zip(anchor, shift, strict=True)))
            for shift in steps
        )
        histogram[occupied] += 1
    return tuple(histogram)


FILLINGS = (Q(0), Q(3, 16), Q(5, 16), Q(1))


def inversion_gap(p):
    """Sharp theta gap for matched A-only inversions with common filler phases."""
    p = Q(p)
    if not 0 <= p <= 1:
        raise ValueError("the filling must lie in [0, 1]")
    return min(2 * p, Q(3, 8), 6 * (1 - p) / 11)


def mixture(p):
    """Atom weights, signal weights and the two violation rates at total filling p.

    The four phases in order are spinless, depleted, enriched and fully active.
    Compute the rates directly from the crystal counts, independently of the bound.
    """
    p = Q(p)
    if not 0 < p <= 1:
        raise ValueError("a normalized signal requires filling in (0, 1]")
    high = next(i for i, x in enumerate(FILLINGS) if x >= p)
    low = high - 1
    atoms = [Q(0)] * len(FILLINGS)
    atoms[high] = (p - FILLINGS[low]) / (FILLINGS[high] - FILLINGS[low])
    atoms[low] = 1 - atoms[high]
    signal = tuple(a * x / p for a, x in zip(atoms, FILLINGS, strict=True))
    # The two pure phases have no balanced centres. Each A-only crystal has
    # 128 centres in the period cell, of which only the 64 B centres can balance.
    rates = tuple(
        1
        - (atoms[1] * counts(inv, depleted_bit)[2] + atoms[2] * counts(inv, enriched_bit)[2])
        / 128
        for inv in (False, True)
    )
    return tuple(atoms), signal, rates


def retention(width):
    """Probability of keeping a true tetrahedron in a true-only priority packing."""
    if width < 3 or width % 2 == 0:
        raise ValueError("use an odd integer width of at least three")
    common = (width - 2) ** 3
    union = 4 * width**3 - 6 * width * (width - 2) ** 2 + 3 * common
    return Q(common, 4 * union)


def packed_statistics(direction, width, parity, include_void=False):
    """True violation fraction and excess M6 / b^6 at half filling."""
    if parity not in (-1, 1):
        raise ValueError("the product of four signs must be ±1")
    true = retention(width) / (2 if include_void else 1)
    void = true if include_void else Q(0)
    theta = Q(5, 8) - 3 * parity * true / 8
    inverted = tuple(tuple(-x for x in r) for r in TETRA)
    excess = true * weights(TETRA, direction)[2] - void * weights(inverted, direction)[2]
    return theta, parity * excess / 8


def check():
    coeff = angular_coefficients()
    print("65536 times the angular coefficients", [str(65536 * x) for x in coeff])
    a, b, c, d, e, f, g = coeff
    assert b > 0 and d > 0 and min(e, f, g) > 0
    assert 2 * c + 2 * d < 0 and c + f / 9 + g / 81 > 0
    assert b + 2 * c / 3 + 4 * e / 9 > 0
    assert a + b / 4 + c / 16 + d / 64 < a
    t = retention(101)
    b_khz = sqrt(unit(3.567, 10.705)) / 750
    print("Retention", t, "edge scale kHz", b_khz)
    for n in DIRECTIONS:
        w = weights(TETRA, n)
        theta, excess = packed_statistics(n, 101, 1)
        assert excess == t * w[2] / 8
        balanced, cancelled = packed_statistics(n, 101, 1, True)
        assert cancelled == 0 and theta < balanced < Q(5, 8)
        print(
            n,
            "W2, W4, W6",
            *map(str, w),
            "M6 shift at L=101 in kHz^6",
            float(excess) * b_khz**6,
        )
    for occupation, filling in [
        (bit, Q(1, 4)),
        (depleted_bit, Q(3, 16)),
        (enriched_bit, Q(5, 16)),
    ]:
        for inverted in (False, True):
            histogram = counts(inverted, occupation)
            assert sum(k * n for k, n in enumerate(histogram)) == 4 * 128 * filling
            theta = 1 - Q(histogram[2], 128)
            print(
                "Filling", filling, "inverted", inverted, "histogram", histogram, "theta", theta
            )
            assert theta == (1 if inverted else Q(5, 8))
    for p in (Q(1, 16), *FILLINGS[1:], Q(1, 2)):
        atoms, signal, (before, after) = mixture(p)
        assert sum(atoms) == sum(signal) == 1
        assert after - before == inversion_gap(p)
        print(
            "Filling",
            p,
            "atom weights",
            *map(str, atoms),
            "signal weights",
            *map(str, signal),
            "theta",
            before,
            after,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
