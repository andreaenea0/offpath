"""Enclose the onset of the path-invisible instability on the continuous fcc torus.

The far-field exclusion independently verifies the X certificate.
Coordinates here are conventional (2π/a). All enclosure arithmetic after
the dyadic trig table uses integers. See docs/stability.md.
"""

import json
import lzma
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz_mat
from stability import DATA, FILES

from offpath import from_phonopy, load_phonopy
from offpath.diamond import FCC
from offpath.mirrors import stencil
from offpath.stability import SCALE, Hessian, verify_vertex

UNIT = 10**14
EDGES = ((0, 1), (1, 2), (2, 0))
CORNERS = tuple(product((0, 1), repeat=3))
TESTS = {
    "nims": ("11.733191", "11.733192", (166818, 373132, 639452)),
    "si32": ("12.713756", "12.713757", (166207, 373523, 639602)),
    "si108": ("13.241595", "13.241596", (166312, 373706, 639000)),
}


@lru_cache(maxsize=65536)
def trig(i, n):
    """Integer approximation to UNIT*cos(πi/n) with a guaranteed error <= 1."""
    i = abs((int(i) + n) % (2 * n) - n)
    if i * 2 == n:
        return 0
    if i * 2 > n:
        return -trig(n - i, n)
    with ctx.workprec(100):
        x = (arb(i) / n).cos_pi() * UNIT
        z = int(x.mid().floor().unique_fmpz())
        if not abs(x - z) < 1:
            z += 1
        if not abs(x - z) < 1:
            raise ArithmeticError("trigonometric table precision")
        return z


def image_bounds(point, n):
    """Interval for the filter at a vertex. Shift cosines by one unit both ways."""
    x = [trig(i, n) for i in point]
    factors = [abs(trig(n - 2 * i, 2 * n)) for i in point] + [abs(sum(x))]
    errors = [1, 1, 1, 3]
    for i, j in EDGES:
        factors.append(abs(x[i] - x[j]))
        errors.append(2)
    lo = prod(max(0, t - e) for t, e in zip(factors, errors))
    hi = prod(t + e for t, e in zip(factors, errors))
    return 16384 * lo**2, 16384 * hi**2, 343 * UNIT**14


def excluded(p, n, eta, b):
    """Test 16 b s² >= eta Ψ, where s=3-sum x_i x_j."""
    # x_i = cos(πt_i) is decreasing. The box is closed, including exterior faces.
    x = [(max(-UNIT, trig(i + 1, n) - 1), min(UNIT, trig(i, n) + 1)) for i in p]
    lo = hi = 3 * UNIT**2
    vand = 1
    for i, j in EDGES:
        a, c = x[i]
        d, e = x[j]
        vals = (a * d, a * e, c * d, c * e)
        lo -= max(vals)
        hi -= min(vals)
        vand *= max(abs(a - e), abs(c - d))
    total = max(abs(sum(v)) for v in zip(*x))
    num = eta.numerator * b.denominator * 1024 * (vand * total) ** 2
    den = eta.denominator * b.numerator * 343 * UNIT**10
    # AM-GM and sum x_i² >= sum x_i x_j give product(1-x_i²) <= (s/3)³.
    if num * hi <= 27 * den:
        return True
    sine2 = prod(UNIT**2 - max(a, -c, 0) ** 2 for a, c in x)
    return num * sine2 <= den * lo**2


def norm_ceiling(block):
    return isqrt(sum(int(x) ** 2 for x in block.flat)) + 1


class Enclosure:
    def __init__(self, hessian):
        self.b = hessian.vertices()["X"][1]
        self.r = np.array(list(hessian.blocks)) @ FCC
        blocks = list(hessian.blocks.values())
        self.rows = fmpz_mat([a.ravel().tolist() for a in blocks])
        norms = list(map(norm_ceiling, blocks))
        self.error = 2 * sum(norms)
        self.d2 = sum(w * int(r @ r) for w, r in zip(norms, self.r))
        kernel, d = stencil()
        self.f2 = Fraction(
            sum(abs(v) * int((r @ FCC) @ (r @ FCC)) for r, v in kernel.items()), d
        )

    def test(self, p, n, eta, margin=None):
        """Strict positivity after paying the margin, or a negative mode for an upper bound."""
        phases = (self.r @ p) % (2 * n)
        cs = [trig(int(i), n) for i in phases]
        sn = [trig(n - 2 * int(i), 2 * n) for i in phases]
        re, im = (fmpz_mat([cs, sn]) * self.rows).tolist()
        lo, hi, d = image_bounds(p, n)
        if margin is None:
            threshold = (eta.numerator * lo * UNIT * SCALE) // (
                eta.denominator * d
            ) - self.error
        else:
            threshold = (
                -((-eta.numerator * hi * UNIT * SCALE) // (eta.denominator * d))
                + self.error
                + margin
            )
        a = [re[i : i + 6] for i in range(0, 36, 6)]
        b = [im[i : i + 6] for i in range(0, 36, 6)]
        for i in range(6):
            a[i][i] -= threshold
        matrix = fmpz_mat(
            [x + [-z for z in y] for x, y in zip(a, b)] + [y + x for x, y in zip(a, b)]
        )
        if matrix != matrix.transpose():
            raise ArithmeticError("trig table broke Hermiticity")
        poly = (-matrix).charpoly().coeffs()
        return any(c < 0 for c in poly) if margin is None else all(c > 0 for c in poly)

    def prove(self, lower, upper, probe, depth=21):
        lo, hi = Fraction(lower), Fraction(upper)
        if not 0 < lo < hi or not self.test(probe, 10**6, hi):
            raise ArithmeticError("no negative upper witness")
        # Tensor linear interpolation has operator error at most sum_i ||∂ii|| h²/8.
        curvature = Fraction(10 * UNIT, 8) * (self.d2 + hi * SCALE * self.f2)
        todo = [(0, 0, 0)]
        count = tests = 0
        for level in range(depth + 1):
            n = 1 << level
            margin = -(-curvature.numerator // (curvature.denominator * n * n))
            passed = {}
            children = []
            for p in todo:
                if not p[0] <= p[1] <= p[2] or 2 * sum(p) > 3 * n:
                    continue
                count += 1
                # At the upper endpoint exclude everything outside the small
                # candidate region. Inside it, certify the lower endpoint.
                inner = all(
                    abs((2 * i + 1) * 500000 - u * n) + 500000 <= 100 * n
                    for i, u in zip(p, probe)
                )
                eta = lo if inner else hi
                if excluded(p, n, eta, self.b):
                    continue
                for c in CORNERS:
                    v = tuple(i + j for i, j in zip(p, c))
                    if (v, inner) not in passed:
                        passed[v, inner] = self.test(v, n, eta, margin)
                    if not passed[v, inner]:
                        children.extend(tuple(2 * i + j for i, j in zip(p, d)) for d in CORNERS)
                        break
            tests += len(passed)
            if not children:
                return level, count, tests
            todo = children
        raise ArithmeticError("unresolved boxes at depth limit")


if __name__ == "__main__":
    for tag, case in TESTS.items():
        h = Hessian.from_model(from_phonopy(load_phonopy(FILES[tag])))
        with lzma.open(DATA / f"{tag}-X.json.xz") as stream:
            verify_vertex(h, "X", json.load(stream))
        result = Enclosure(h).prove(*case)
        print(tag, case[:2], "depth, boxes, vertex tests", result, flush=True)
