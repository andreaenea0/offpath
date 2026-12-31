"""Sharp radii under a displacement cap on the eight physical diamond sites."""

from itertools import combinations_with_replacement, permutations
from math import prod

import numpy as np
from flint import fmpz_mat
from recoil_aperture import jets, numerator, outer, trig, verify_box

from offpath.recoil import LOCAL_ROWS, LOCAL_STARS, SCALE, local


def components(g, parity):
    """Coefficients of Re F and Im F for a star under site interchange."""
    if g[0] % 2:
        assert sum(g) % 4 == 3
        return 1, -parity
    real = (-1) ** (sum(g) // 2) == parity
    return (1, 0) if real else (0, 1)


def moment(g, parity):
    a, b = components(g, parity)
    return [v * (a if i < 4 else b) for i, v in enumerate(jets(g))]


def check_ranks():
    # fcc invariance leaves all-odd and all-even triples. Count one of
    # each conjugate pair. The imaginary part vanishes with a zero index.
    expected = {
        g
        for g in combinations_with_replacement(range(6), 3)
        if len({x % 2 for x in g}) == 1 and sum(x * x for x in g) <= 27
    }
    assert sorted(expected) == sorted(tuple(sorted(map(abs, g))) for g in LOCAL_STARS)
    for name, r in (("all", 20), ("allowed", 27)):
        cols = [
            moment(g, -1)
            for g in LOCAL_STARS
            if sum(i * i for i in g) < r and (name == "all" or sum(g) % 4 != 2)
        ]
        rank = fmpz_mat(cols).rank()
        assert fmpz_mat(cols + [[1, 0, 0, 0, 0, 0]]).rank() == rank + 1
        q, dq, w, _ = LOCAL_ROWS[name]
        for coef, parity, target in [(q, -1, dq), (w, 1, 0)]:
            m = fmpz_mat([moment(g, parity) for g in LOCAL_STARS])
            assert fmpz_mat([list(coef)]) * m == fmpz_mat([[target, 0, 0, 0, 0, 0]])
        rule = local(name)
        r2 = np.sum(rule.g**2, axis=1)
        assert r2[rule.p != 0].max() == r
        assert r2[rule.v != 0].max() == (24 if name == "all" else 27)
        if name == "allowed":
            assert not np.any(rule.g.sum(1) % 4 == 2)

    # Symmetric functions with no terms below degree six at R<24.
    stars = [
        g
        for g in LOCAL_STARS
        if sum(i * i for i in g) < 24 and (components(g, 1)[0] or prod(g))
    ]
    m = fmpz_mat([moment(g, 1) for g in stars])
    vec = [-8, -1, 60, -66, 28, 12, 3]
    assert len(stars) == 7 and m.rank() == 6
    assert (fmpz_mat([vec]) * m).is_zero()

    # Sixth derivative at zero along a direction d. Even total degree
    # kills all sine products. Divide by 6! after averaging permutations.
    def derivative(d):
        return -sum(
            c
            * components(g, 1)[0]
            * sum(
                sum(x * y for x, y in zip(p, v, strict=True)) ** 6
                for p in permutations(g)
                for v in [d, (d[0], -d[1], -d[2]), (-d[0], d[1], -d[2]), (-d[0], -d[1], d[2])]
            )
            for g, c in zip(stars, vec, strict=True)
        )

    assert derivative((1, 0, 0)) == -6 * 720 * 24
    assert derivative((1, 1, 1)) == 14 * 720 * 24


def basis(g, parity, orientation):
    real, imag = components(g, parity)

    def term(perm):
        c = outer(*(trig(abs(n)) for n in perm))
        s = outer(*(trig(abs(n), True) * (-1 if n < 0 else 1) for n in perm))
        return real * c - orientation * imag * s

    return sum(term(p) for p in permutations(g))


def check():
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check_ranks()
    for name, bound in (("all", 63), ("allowed", 19)):
        q, dq, w, dw = LOCAL_ROWS[name]
        count = 0
        for sign in (-1, 1):
            # basis() sums six permutations and clears the common denominator.
            one = basis((0, 0, 0), 1, sign)

            def row(weights, parity, sign=sign):
                return sum(
                    c * basis(g, parity, sign)
                    for c, g in zip(weights, LOCAL_STARS, strict=True)
                    if c
                )

            error = dw * (dq * one - row(q, -1))
            radius = dq * row(w, 1)
            v, _ = numerator(False, sign)
            count += verify_box(radius - error) + verify_box(radius + error)
            count += verify_box(bound * dq * dw * v - 27 * SCALE * radius)
        print(f"{name} transfers, {count:,} exact signs. Radius at most {bound} L.")


if __name__ == "__main__":
    check()
