"""Compare both local Fourier witnesses with a loss on the entire angular torus.

Write C = prod cos(t_i), S = prod sin(t_i) and D8 = 1 - C - S. This checks
the radius rows alone. Their use with an unmodified local contrast interval
still requires the support condition in offpath.recoil.local.

Run with the proof dependencies installed. All coefficients are Python integers.
"""

from fractions import Fraction
from itertools import product
from math import comb, gcd

import numpy as np
from recoil_aperture import outer
from recoil_local import basis

from offpath.recoil import LOCAL_ROWS, LOCAL_STARS


def loss(csign, ssign):
    """Return 6 D8³ times prod(1+h_i²)^6 with h_i = tan(theta_i/2).

    The first-quadrant angles satisfy cos(theta_i) = |cos(t_i)|. The two
    signs recover C and S from their absolute values. Expand the trinomial
    in powers of |C| and |S|, keeping the sixfold multiplicity of basis().
    """
    result = np.zeros((13, 13, 13), dtype=object)
    for i in range(4):
        for j in range(4 - i):
            term = np.array([1], dtype=object)
            for factor, power in (
                ([1, 0, -1], i),
                ([0, 2, 0], j),
                ([1, 0, 1], 6 - i - j),
            ):
                for _ in range(power):
                    term = np.convolve(term, factor)
            weight = comb(3, i) * comb(3 - i, j) * (-csign) ** i * (-ssign) ** j
            result += 6 * weight * outer(term, term, term)
    return result


def witness(weights, csign, ssign):
    """Clear the same denominator in the integer numerator of a radius row."""
    result = np.zeros((13, 13, 13), dtype=object)
    for g, weight in zip(LOCAL_STARS, weights, strict=True):
        if not weight:
            continue
        # With odd frequencies the cosine and sine products acquire signs
        # csign and ssign. With even frequencies their signs are 1 and
        # csign*ssign. The signed representative inside basis() also matters.
        if len({k % 2 for k in g}) != 1 or max(map(abs, g)) > 6:
            raise ValueError(f"unsupported star {g}")
        scale = csign if g[0] % 2 else 1
        result += weight * scale * basis(g, 1, csign * ssign)
    return result


def bernstein(poly):
    """Unnormalised Bernstein coefficients on the ordered half-angle cube.

    Symmetry allows 1 >= h1 >= h2 >= h3 >= 0. Substitute (u, uv, uvw)
    to cover that simplex, including the faces on which some h_i vanish.
    """
    result = np.zeros((37, 25, 13), dtype=object)
    for i, j, k in np.ndindex(poly.shape):
        result[i + j + k, j + k, k] = poly[i, j, k]
    for axis, size in enumerate(result.shape):
        # Elevate x^i by multiplying by (x + (1-x))^(degree-i).
        matrix = np.array(
            [
                [comb(size - 1 - i, j - i) if i <= j else 0 for j in range(size)]
                for i in range(size)
            ],
            dtype=object,
        )
        result = np.swapaxes(np.swapaxes(result, axis, -1) @ matrix, axis, -1)
    return result


def check():
    # Constants for the primitive integer rows, before the factors 9/8
    # and 1/70 in the respective local() witnesses.
    for name, lower, upper in (("all", 38, 76), ("allowed", 64, 2817)):
        _, _, weights, denominator = LOCAL_ROWS[name]
        common = gcd(*weights)
        factor = Fraction(common, denominator)
        if factor <= 0:
            raise ValueError("the radius row needs a positive scale")
        count = 0
        for csign, ssign in product((-1, 1), repeat=2):
            radius = bernstein(witness(weights, csign, ssign))
            cost = common * bernstein(loss(csign, ssign))
            if np.any(radius < lower * cost) or np.any(radius > upper * cost):
                raise ArithmeticError(f"failed comparison for {name}, signs {csign}, {ssign}")
            count += 2 * radius.size
        print(
            f"{name} transfers, {count:,} exact signs. "
            f"{lower * factor} D8³ <= W <= {upper * factor} D8³."
        )


if __name__ == "__main__":
    check()
