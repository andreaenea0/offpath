"""Certify a sign reversal for the cubic average of every perfect texture.

See docs/dipolar.md. The proof checks a rectangle by affine interpolation.
All interval endpoints and decisions use fractions, including at the corners.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import ceil

import dipolar
import pair_nmr

# Outward decimal bounds. These are checked against the Fourier sums below.
BOX = (
    (Q("-1.4461"), Q("-0.6463")),
    (Q("-4.1261"), Q("-3.7968")),
)


def envelope(sums):
    """Cover both coordinates separately. This discards their dependence safely."""
    axes = zip(*sums.layers, strict=True)
    return tuple(
        dipolar.Ball(
            Q(coeff[0], dipolar.SCALE),
            Q(sum(map(abs, coeff[1:])), dipolar.SCALE) + sums.fcc_error,
        )
        for coeff in axes
    )


@dataclass(frozen=True)
class Witness:
    target: tuple[Q, Q]
    weights: tuple[dipolar.Ball, ...]
    rho: dipolar.Ball
    ceiling: Q

    @property
    def max_gap(self):
        return self.ceiling - self.rho.value + self.rho.error


def witness(patterns, target):
    """Subtract the requested moments from each stripe before solving for zero."""
    a, b = target
    translated = [(x - dipolar.Ball(a, Q(0)), y - dipolar.Ball(b, Q(0))) for x, y in patterns]
    weights, rho = pair_nmr.match(translated)
    ceiling = (a - pair_nmr.LAMBDA * b + pair_nmr.INTERCEPT) / 12
    return Witness(target, weights, rho, ceiling)


def check():
    box = envelope(dipolar.lattice())
    print("Perfect textures, [100] and [111] corrections", *map(str, box))
    assert all(value.inside(*limits) for value, limits in zip(box, BOX, strict=True))

    # The upper and lower bounds must concern the same ordered pair of moments.
    radius = pair_nmr.RADIUS
    rows = pair_nmr.lattice(radius)
    proof = pair_nmr.certificate(rows, radius, pair_nmr.GRID)
    assert proof.intercept < pair_nmr.INTERCEPT
    assert pair_nmr.STRIPES == ((1024, -1), (2, 1), (4, 1))
    patterns = pair_nmr.stripes(rows, radius)
    # Each row of the corner table in docs/dipolar.md is checked separately.
    floors = [
        ("0.0039", "0.3796"),
        ("0.0054", "0.3784"),
        ("0.0915", "0.4437"),
        ("0.0930", "0.4425"),
    ]
    for target, (weight_min, rho_min) in zip(product(*BOX), floors, strict=True):
        result = witness(patterns, target)
        print("Corner", *map(float, target), "weights", *map(str, result.weights))
        upper = ceil(result.ceiling * 10**7) / 10**7
        gap = ceil(result.max_gap * 10**7) / 10**7
        print("rho", result.rho, "ceiling ≤", upper, "gap ≤", gap)
        assert all(w.inside(weight_min, "0.619") for w in result.weights)
        assert result.rho.inside(rho_min, "0.4486")
        assert result.ceiling < Q("0.457")
        assert result.max_gap < Q("0.0132")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
