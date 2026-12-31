"""Independent interval checks on the exact binary64 Fourier model.

The optional dependency is imported only here. FLINT precision is scoped but
process-global. Run independent verifications in different processes.
"""

from itertools import product

import numpy as np
from flint import acb, acb_mat, arb, ctx


def _real(x):
    return arb(float(x))


def _complex(z):
    return acb(_real(z.real), _real(z.imag))


def _squared(tol):
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("the threshold must be finite and nonnegative")
    return _real(tol) ** 2


class _Series:
    def __init__(self, m):
        self.rows = [[int(v) for v in r] for r in m.r]
        self.matrices = [acb_mat(a.tolist()) for a in m.c]
        self.norms = [sum((_real(v) ** 2 for v in a.flat if v), arb(0)).sqrt() for a in m.c]

    def value(self, q):
        total = 0
        for r, a in zip(self.rows, self.matrices):
            phase = 2 * sum(i * x for i, x in zip(r, q))
            term = a * acb(phase.cos_pi(), phase.sin_pi())
            total = term if isinstance(total, int) else total + term
        return total

    def penalty(self, direction):
        # pi^2/2 < 5. R is integral and all sums below use ball arithmetic.
        return 5 * sum(
            n * sum(x * k for x, k in zip(direction, r)) ** 2
            for n, r in zip(self.norms, self.rows)
        )


def _positive(a, shift):
    """Prove A+shift I positive definite by interval congruence.

    The approximate preconditioner can be arbitrary. Strict diagonal dominance
    with positive diagonal after congruence proves the original matrix PD.
    """
    s = a.nrows()
    b = a.tolist()
    for i in range(s):
        b[i][i] += shift
    try:
        l = np.linalg.cholesky(np.array(b, dtype=complex))
        v = acb_mat(np.linalg.inv(l).tolist())
    except (np.linalg.LinAlgError, ValueError, OverflowError):
        return False
    rows = (v * acb_mat(b) * v.conjugate().transpose()).tolist()
    return all(
        row[i].real > sum(abs(z) for j, z in enumerate(row) if i != j)
        for i, row in enumerate(rows)
    )


def verify_witness(model, q, tol, denominator=1):
    """Prove a Rayleigh quotient below -tol² at q / denominator."""
    if not isinstance(denominator, int) or denominator < 1:
        raise ValueError("expected a positive integer denominator")
    if np.shape(q) != (model.ndim,) or not np.isfinite(q).all():
        raise ValueError("invalid wavevector")
    _, v = model.mode(np.array(q) / denominator)
    with ctx.workprec(100):
        a = _Series(model).value(
            [
                arb(int(x)) / denominator
                if isinstance(x, (int, np.integer))
                else _real(x) / denominator
                for x in q
            ]
        )
        col = acb_mat([[_complex(z)] for z in v])
        row = col.conjugate().transpose()
        return ((row * a * col)[0, 0].real + _squared(tol) * (row * col)[0, 0].real) < 0


def _cover(series, basis, threshold, limit, origin=None):
    """Cover the image of a parameter cube by recursively bisected boxes."""
    costs = [series.penalty(axis) for axis in basis]
    d = len(costs)
    cache = {}
    stack = [((0.0,) * d, (1.0,) * d, 0)]
    count = 0
    while stack:
        lo, hi, depth = stack.pop()
        if count >= limit or depth >= 48:
            return False, count
        count += 1
        errors = [c * (_real(b) - _real(a)) ** 2 for c, a, b in zip(costs, lo, hi)]
        shift = threshold - sum(errors)
        for t in product(*zip(lo, hi)):
            if t not in cache:
                q = [sum(_real(x) * k for x, k in zip(t, col)) for col in zip(*basis)]
                if origin is not None:
                    q = [a + b for a, b in zip(origin, q)]
                if len(cache) >= 64:
                    cache.pop(next(iter(cache)))
                cache[t] = series.value(q)
            if not _positive(cache[t], shift):
                j = max(range(d), key=lambda i: float(errors[i]))
                mid = (lo[j] + hi[j]) / 2
                cut = (mid,)
                stack.append((lo, hi[:j] + cut + hi[j + 1 :], depth + 1))
                stack.append((lo[:j] + cut + lo[j + 1 :], hi, depth + 1))
                break
    return True, count


def certify(model, tol, *, path=None, max_boxes=4096):
    """Prove a strict global or continuous-path bound. Failure is inconclusive."""
    with ctx.workprec(100):
        threshold = _squared(tol)
        series = _Series(model)
        if path is None:
            axes = [[arb(int(i == j)) for j in range(model.ndim)] for i in range(model.ndim)]
            ok, count = _cover(series, axes, threshold, max_boxes)
        else:
            count = 0
            ok = False
            for (_, a), (_, b) in path:
                if np.shape([a, b]) != (2, model.ndim) or not np.isfinite([a, b]).all():
                    raise ValueError("invalid path segment")
                start = list(map(_real, a))
                delta = [_real(y) - x for x, y in zip(start, b)]
                ok, n = _cover(series, [delta], threshold, max_boxes - count, start)
                count += n
                if not ok:
                    break
        return {
            "status": "certified" if ok else "unresolved",
            "boxes": count,
            "domain": "path" if path is not None else "torus",
            "threshold_thz": tol,
        }


def verify_minimum(model, m, n, tol):
    """Check all rational points of smaller order, modulo time reversal."""
    from .cell import grid_order, kernel

    kernel(m, n)
    if model.ndim != 3:
        raise ValueError("the cell proof requires three dimensions")
    count = 0
    ok = verify_witness(model, m, tol, denominator=n)
    if ok:
        with ctx.workprec(100):
            threshold = _squared(tol)
            series = _Series(model)
            for d in range(1, n):
                for r in grid_order(d):
                    count += 1
                    if not _positive(series.value([arb(x) / d for x in r]), threshold):
                        return {"status": "unresolved", "points": count}
    return {"status": "certified" if ok else "unresolved", "points": count}


def verify_window(model, path, m, n, lower, upper, *, max_boxes=4096):
    """Prove a path exclusion and common minimum index over [lower, upper].

    Round outwards by one binary64 step to include decimal user inputs.
    The path and every smaller order must clear the smallest threshold.
    The same order-n witness must still cross the largest threshold.
    """
    if path is None or not 0 < lower <= upper < np.inf:
        raise ValueError("provide a path and finite positive thresholds in ascending order")
    lo = float(np.nextafter(float(lower), -np.inf))
    hi = float(np.nextafter(float(upper), np.inf))
    if not np.isfinite(hi):
        raise ValueError("upper endpoint out of range")
    witness = verify_witness(model, m, hi, denominator=n)
    result = {
        "status": "unresolved",
        "window_thz": [float(lower), float(upper)],
        "upper_bound_thz": hi,
        "upper_witness": witness,
    }
    if not witness:
        return result
    result["minimum"] = verify_minimum(model, m, n, lo)
    if result["minimum"]["status"] != "certified":
        return result
    result["path"] = certify(model, lo, path=path, max_boxes=max_boxes)
    if result["path"]["status"] == "certified":
        result["status"] = "certified"
    return result


def verify_source(model, grid, tol):
    """Check all pinned matrices, or certify one forcing point by Rayleigh quotient."""
    with ctx.workprec(100):
        threshold = _squared(tol)
        series = _Series(model)
        complete = True
        for row in grid.numerators:
            m = row.tolist()
            a = series.value([arb(x) / grid.index for x in m])
            if not _positive(a, threshold):
                if verify_witness(model, m, tol, denominator=grid.index):
                    return "forced_hit"
                complete = False
        return "clear_extension" if complete else "unresolved"
