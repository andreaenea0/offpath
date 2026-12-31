"""A local interval proof for an isolated, charged two-band degeneracy.

The input coefficients, basis and box are the exact stored binary64 values.
See docs/isotopes.md for the Schur chart, orientation and type tests.
"""

from dataclasses import dataclass

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from .model import Model


@dataclass(frozen=True)
class Certificate:
    center: tuple
    radii: tuple
    band: int
    chirality: int
    cone: str
    contraction_bound: float


def _sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError("unresolved determinant")


def _block(h, rows, cols):
    return acb_mat([[h[i, j] for j in cols] for i in rows])


def _system(c, waves, x, pair, band):
    n = c.shape[1]
    weights = [[], [], [], []]
    for wave in waves:
        s, co = sum(w * t for w, t in zip(wave, x[:3])).sin_cos_pi()
        phase = acb(co, s)
        weights[0].append(phase)
        for j, w in enumerate(wave):
            weights[j + 1].append(phase * acb(0, w * arb.pi()))
    entries = acb_mat(weights) * acb_mat(c.reshape(-1, n * n).tolist())
    mats = [acb_mat(n, n, [entries[k, i] for i in range(n * n)]) for k in range(4)]
    minus_eye = acb_mat((-np.eye(n, dtype=int)).tolist())
    h = mats[0] + minus_eye * x[3]
    rest = [i for i in range(n) if i not in pair]
    z = acb_mat(n, 2)
    for k, i in enumerate(pair):
        z[i, k] = 1
    if rest:
        block = _block(h, rest, rest)
        # Inertia by congruence. A single unresolved minor can be
        # bypassed when the corresponding 2x2 pivot is indefinite.
        prev, negative, k = 1, 0, 1
        while k <= len(rest):
            d = _block(block, range(k), range(k)).det().real
            if not (d > 0 or d < 0) and k < len(rest):
                k += 1
                d = _block(block, range(k), range(k)).det().real
                if _sign(d) == prev:
                    raise ArithmeticError("unresolved two-dimensional pivot")
            new = _sign(d)
            negative += int(new != prev)
            prev = new
            k += 1
        if negative != band - 1:
            raise ArithmeticError("wrong inertia for the requested gap")
        bottom = -block.inv() * _block(h, rest, pair)
        for k, i in enumerate(rest):
            for j in range(2):
                z[i, j] = bottom[k, j]

    def project(a):
        s = z.conjugate().transpose() * a * z
        u, v = s[0, 0].real, s[1, 1].real
        return [s[0, 1].real, -s[0, 1].imag, (u - v) / 2, (u + v) / 2]

    return arb_mat([project(h)]).transpose(), arb_mat(
        [project(m) for m in [*mats[1:], minus_eye]]
    ).transpose()


def certify(model, node, *, basis=None, radius=1e-8, spectral_radius=1e-5, bits=112):
    """Prove existence, uniqueness in a four-box, band index and chirality.

    A failed test raises an exception and makes no exclusion claim. The proof
    does not assume the numeric chirality or tilt supplied by the locator.
    """
    m = Model(model.r, model.c)
    b = np.eye(3) if basis is None else np.asarray(basis, float)
    center = tuple(map(float, (*node.point, node.eigenvalue)))
    radii = (float(radius),) * 3 + (float(spectral_radius),)
    pair = tuple(node.chart)
    if (
        m.ndim != 3
        or b.shape != (3, 3)
        or not np.isfinite(b).all()
        or len(center) != 4
        or not np.isfinite(center + radii).all()
        or min(radii) <= 0
        or len(pair) != 2
        or len(set(pair)) != 2
        or any(i not in range(m.size) for i in pair)
        or node.band not in range(1, m.size)
    ):
        raise ValueError("invalid box, band or Schur chart")
    with ctx.workprec(bits):
        waves = [
            [2 * sum(int(w) * arb(float(a)) for w, a in zip(r, row)) for row in b] for r in m.r
        ]
        x = list(map(arb, center))
        box = [arb(t, r) for t, r in zip(center, radii)]
        f, j = _system(m.c, waves, x, pair, node.band)
        _, jac = _system(m.c, waves, box, pair, node.band)
        pre = j.inv().mid()
        _sign(pre.det())
        rem = arb_mat(np.eye(4, dtype=int).tolist()) - pre * jac
        delta = pre * f
        rows = [
            (abs(delta[i, 0]) + sum(abs(rem[i, k]) * radii[k] for k in range(4))) / radii[i]
            for i in range(4)
        ]
        if not all(v < 1 for v in rows):
            raise ArithmeticError("fixed-point enclosure failed")
        charge = -_sign(jac.det())
        metric = arb_mat(
            [
                [
                    jac[3, i] * jac[3, j] - sum(jac[k, i] * jac[k, j] for k in range(3))
                    for j in range(3)
                ]
                for i in range(3)
            ]
        )
        d = metric.det()
        cone = "I" if d < 0 else "II" if d > 0 else "unresolved"
        upper = max(float(v.upper()) for v in rows)
        return Certificate(
            center, radii, node.band, charge, cone, float(np.nextafter(upper, np.inf))
        )
