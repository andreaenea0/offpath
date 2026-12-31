"""Exact certificates for |s - Q| <= W' <= E^3 at squared radius 48.

The upper bound and the opposite-sign region use integer polynomials in
u_i = cos(2t_i). The equal-sign region reuses the half-angle coordinates
and exact quadratic-integer arithmetic of the aperture proof.
"""

from itertools import permutations, product
from math import comb, prod

import numpy as np
from flint import fmpz_mpoly_ctx
from recoil_aperture import check_far_identity, numerator, outer, trig, verify_box

from offpath.recoil import SCALE, SHARP_STARS, SHARP_WEIGHTS


def bernstein(poly, degrees):
    """Check signs in the unnormalised tensor Bernstein basis of the unit cube."""
    if tuple(map(int, poly.degrees())) != degrees:
        raise ArithmeticError("unexpected polynomial degrees")
    coeff = np.zeros(tuple(d + 1 for d in degrees), dtype=object)
    for indices, value in poly.to_dict().items():
        coeff[tuple(map(int, indices))] = int(value)
    for axis, d in enumerate(degrees):
        matrix = np.array(
            [[comb(d - i, j - i) if i <= j else 0 for j in range(d + 1)] for i in range(d + 1)],
            dtype=object,
        )
        coeff = np.swapaxes(np.swapaxes(coeff, axis, -1) @ matrix, axis, -1)
    if coeff.min() < 0:
        raise ArithmeticError("negative Bernstein coefficient")
    return coeff.size


def angular_polynomials():
    """Verify the displayed expansion and return 864 W' in integer arithmetic."""
    x, y, z = fmpz_mpoly_ctx.get(("x", "y", "z")).gens()
    s1, s2, s3 = x + y + z, x * y + y * z + z * x, x * y * z
    w = (
        864
        - 72 * s1**2 * s2
        - 144 * s1**2
        - 216 * s1 * s3
        + 576 * s2**2
        - 432 * s2
        - 864 * s3**2
    )

    # Real part of each star mean. T_j(cos(2t)) = cos(2jt).
    table = [(1, u, 2 * u**2 - 1, 4 * u**3 - 3 * u) for u in (x, y, z)]
    total = 0
    for g, weight in zip(SHARP_STARS, SHARP_WEIGHTS, strict=True):
        assert all(i in (0, 2, 4, 6) for i in g) and sum(g) % 4 == 0
        for perm in permutations(g):
            total += weight * prod(table[i][m // 2] for i, m in enumerate(perm))
    assert 18 * total == w  # 864 / (six permutations * weight denominator eight)
    assert w(0, 0, 0) == 864 and w(1, 1, -1) == 1152
    return (x, y, z), (s1, s2, s3), w


def check_ordered():
    """After permutation and site exchange, u=(X, ±XY, ±XYZ) covers the cube."""
    (x, y, z), (s1, s2, s3), w = angular_polynomials()
    v = 32 * (3 - s2) ** 3
    count = 0
    for second, third in product((1, -1), repeat=2):
        args = (x, second * x * y, third * x * y * z)
        count += bernstein((v - w).compose(*args), (6, 6, 3))
        if second == -1:
            # Here |s3| = -third*s3. These bounds handle both signs and p=0.
            lower = w - 864 + 81 * third * s3 + 216 * (s1 + s3) ** 2
            count += bernstein(lower.compose(*args), (6, 4, 3))
            count += bernstein((w - 648).compose(*args), (6, 4, 3))
    # Cauchy bound on |Q| in the opposite-sign region.
    assert 270**2 * 4 + 125**2 < 2 * (7 * 64) ** 2
    return count


def check_half_angles():
    """Use the same positive denominator as the 1-Q numerator."""
    count = 0
    for mirror in (False, True):
        w = np.zeros((13, 13, 13), dtype=object)
        for g, weight in zip(SHARP_STARS, SHARP_WEIGHTS, strict=True):
            for perm in permutations(g):
                sign = (-1) ** (int(mirror) * (perm[2] // 2))
                w += sign * weight * outer(*(trig(n) for n in perm))
        w *= (27 * SCALE) // 8
        for parity in (1, -1):
            _, error = numerator(mirror, parity)
            count += verify_box(w + error) + verify_box(w - error)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check_far_identity()
    print(
        f"Verified {check_ordered():,} integer and {check_half_angles():,} quadratic-integer signs."
    )
