"""Exact aperture and pointwise bounds for the odd-star recoil contrast.

Run directly with NumPy. All certificate operations use Python integers.
See docs/recoil-aperture.md for the two angular regions and sharpness proof.
"""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, prod

import numpy as np

from offpath.recoil import SCALE, STARS, WEIGHTS


def jets(g):
    x, y, z = (t * t for t in g)
    return (
        1,
        x + y + z,
        x * x + y * y + z * z,
        x * y + y * z + z * x,
        prod(g),
        prod(g) * (x + y + z),
    )


def check_jets():
    """Exhaust all stars and check the linear obstruction below squared radius 43."""
    possible = {
        (a, b, c if (a + b + c) % 4 == 3 else -c)
        for c, b, a in combinations_with_replacement((1, 3, 5), 3)
        if a * a + b * b + c * c <= 43
    }
    assert possible == set(STARS)
    matrix = np.array([jets(g) for g in STARS], dtype=object)
    np.testing.assert_array_equal(matrix.T @ WEIGHTS, [SCALE, 0, 0, 0, 0, 0])
    np.testing.assert_array_equal(matrix.T @ [-1, 2, 0, -1, -1, 1, 0], [0] * 6)
    minor = np.delete(matrix, 5, axis=0)
    # Leibniz expansion. Dimension six, with only 720 permutations.
    det = 0
    for perm in permutations(range(6)):
        inversions = sum(j > k for i, j in enumerate(perm) for k in perm[i + 1 :])
        det += (-1) ** inversions * prod(minor[i, j] for i, j in enumerate(perm))
    assert abs(det) == 19327352832
    below = matrix[matrix[:, 1] < 43]
    np.testing.assert_array_equal(below @ [189, -46, 1, 6, -84, 4], [0] * 6)


def outer(f, g, h):
    return f[:, None, None] * g[None, :, None] * h[None, None, :]


def check_far_identity():
    """Check P(u) = E(u) + O(u) by polynomial coefficients in u_i = cos(2t_i)."""
    # cos(mt)/cos(t), in ascending powers of u, m odd.
    chebyshev = {1: [1, 0, 0], 3: [-1, 2, 0], 5: [-1, -2, 4]}
    polys = {m: np.array(coeffs, dtype=object) for m, coeffs in chebyshev.items()}
    lhs = np.zeros((3, 3, 3), dtype=object)
    for star, weight in zip(STARS, WEIGHTS, strict=True):
        assert sum(star) % 4 == 3
        for perm in permutations(star):
            lhs += weight * outer(*(polys[abs(m)] for m in perm))
    # Independently construct 256(E+O) using elementary symmetric polynomials.
    unit = np.eye(3, dtype=object)
    s1 = list(unit)
    s2 = [sum(pair) for pair in combinations(s1, 2)]
    s3 = [sum(unit)]
    rhs = np.zeros_like(lhs)
    for coeff, terms in [
        (302, ()),
        (24, (s1, s1)),
        (42, (s1, s3)),
        (-172, (s2,)),
        (80, (s1,)),
        (-21, (s1, s2)),
        (77, (s3,)),
    ]:
        for factors in product(*terms):
            rhs[tuple(sum(factors, np.zeros(3, dtype=object)))] += coeff
    np.testing.assert_array_equal(lhs * 256, rhs * (6 * SCALE))


def trig(n, sine=False, power=1):
    """Polynomial for cos(nt)^power or sin(nt)^power times (1+x²)^6, x=tan(t/2)."""
    cycle = (0, 1, 0, -1) if sine else (1, 0, -1, 0)
    core = [comb(2 * n, j) * cycle[j % 4] for j in range(2 * n + 1)]
    a = np.array([1], dtype=object)
    for _ in range(power):
        a = np.convolve(a, core)
    for _ in range(6 - n * power):
        a = np.convolve(a, [1, 0, 1])
    return a


def numerator(mirror, parity):
    """Common positive multiple of V, 1 and Q in half-angle coordinates."""
    one = outer(*[trig(2, power=0)] * 3)
    v = np.zeros_like(one)
    q = np.zeros_like(one)
    # Expand 27V = (3 - u_1 u_2 - u_2 u_3 - u_3 u_1)^3.
    for terms in product(range(4), repeat=3):
        m = [sum(j not in (k, 3) for j in terms) for k in range(3)]
        const = terms.count(3)
        sign = (-1) ** (3 - const + mirror * m[2])
        v += sign * 3**const * outer(*(trig(2, power=k) for k in m))
    for star, weight in zip(STARS, WEIGHTS, strict=True):
        for perm in permutations(star):
            for sine, multiplier in ((False, 1), (True, -parity)):
                factors = []
                for i, index in enumerate(perm):
                    n = abs(index)
                    sign = -1 if sine and index < 0 else 1
                    if mirror and i == 2:
                        f = (-1) ** ((n - 1) // 2) * trig(n, not sine)
                    else:
                        f = trig(n, sine)
                    factors.append(sign * f)
                q += multiplier * weight * outer(*factors)
    return 6 * SCALE * v, 27 * (6 * SCALE * one - q)


def nonnegative(a, b):
    """Return whether a+b√2 ≥ 0 using only rational comparisons."""
    if a >= 0:
        return b >= 0 or a * a >= 2 * b * b
    return b > 0 and a * a <= 2 * b * b


def verify_box(poly):
    """Substitute (x,y,z)=(r X Z,r Y Z,r Z), r=√2−1. Check Bernstein signs."""
    real = np.zeros((13, 13, 37), dtype=object)
    root = np.zeros_like(real)
    a, b = 1, 0
    powers = []
    for _ in range(37):
        powers.append((a, b))
        a, b = 2 * b - a, a - b
    for i, j, k in np.ndindex(poly.shape):
        n = i + j + k
        a, b = powers[n]
        real[i, j, n] = poly[i, j, k] * a
        root[i, j, n] = poly[i, j, k] * b
    pair = np.stack((real, root))
    for axis in (1, 2, 3):
        d = pair.shape[axis] - 1
        # Unnormalised Bernstein coefficients. Multiply x^i by (x+(1-x))^(d-i).
        matrix = np.array(
            [[comb(d - i, j - i) if i <= j else 0 for j in range(d + 1)] for i in range(d + 1)],
            dtype=object,
        )
        pair = np.swapaxes(np.swapaxes(pair, axis, -1) @ matrix, axis, -1)
    if not all(nonnegative(a, b) for a, b in zip(pair[0].flat, pair[1].flat, strict=True)):
        raise ArithmeticError("negative Bernstein coefficient")
    return pair[0].size


def check():
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check_jets()
    check_far_identity()
    count = 0
    for mirror, parity in product((False, True), (1, -1)):
        v, error = numerator(mirror, parity)
        count += verify_box(v + error) + verify_box(v - error)
    print(f"Squared aperture 43. Verified {count:,} Bernstein signs in Z[sqrt(2)].")


if __name__ == "__main__":
    check()
