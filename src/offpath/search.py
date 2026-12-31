"""Deterministic floating-point search. A scan is never an interval certificate."""

from dataclasses import dataclass
from itertools import product

import numpy as np

from .model import signed_frequency, symmetry_path


def _check(tol):
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("the threshold must be finite and nonnegative")


@dataclass(frozen=True)
class Result:
    status: str
    q: tuple[float, ...]
    frequency_thz: float
    samples: int
    threshold_thz: float
    excluded_fraction: float | None = None


def _result(q, value, samples, tol, other, excluded=None):
    return Result(
        "witness" if value < -(tol**2) else other,
        tuple(map(float, q)),
        float(signed_frequency(value)),
        samples,
        tol,
        excluded,
    )


def path_scan(model, tol, *, points=101, path=None):
    """Sample each segment independently. Count shared endpoints on both segments."""
    _check(tol)
    if points < 2:
        raise ValueError("need at least two points per segment")
    if path is None:
        path = symmetry_path(model)
    q = np.concatenate([np.linspace(a, b, points) for (_, a), (_, b) in path])
    values = model.lowest(q)
    j = values.argmin()
    return _result(q[j], values[j], len(q), tol, "no_sample_hit")


def _polish(model, q, value, remaining):
    """Local pattern search, allowing oblique steps and periodic crossings."""
    directions = np.array(list(product((-1, 0, 1), repeat=model.ndim)))
    directions = directions[np.any(directions, axis=1)]
    step = 1 / 16
    spent = 0
    while remaining - spent >= len(directions) and step >= 2**-16:
        trials = (q + step * directions + 0.5) % 1 - 0.5
        vals = model.lowest(trials)
        spent += len(trials)
        k = vals.argmin()
        if vals[k] < value:
            q, value = trials[k], vals[k]
        else:
            step /= 2
    return q, value, spent


def search(model, tol, *, budget=4096, refine=True):
    """Bisect boxes along the largest contribution to the interpolation error.

    Process one level at a time. Reuse shared vertices modulo reciprocal lattice
    vectors. If a level is incomplete, report only previously excluded volume.
    """
    _check(tol)
    if not isinstance(budget, int) or budget < 1:
        raise ValueError("budget must be a positive integer")
    costs = (np.pi**2 / 2) * (np.linalg.norm(model.c, axis=(1, 2)) @ model.r.astype(float) ** 2)
    d = model.ndim
    active = [(np.zeros(d), np.ones(d))]
    cache = {}
    excluded = 0.0
    while active:
        corners = [list(product(*zip(lo, hi % 1))) for lo, hi in active]
        new = dict.fromkeys(q for cube in corners for q in cube if q not in cache)
        batch = list(new)[: budget - len(cache)]
        if batch:
            cache.update(zip(batch, model.lowest(batch)))
        best = min(cache, key=cache.get)
        if cache[best] < -(tol**2) or len(batch) < len(new):
            break
        next_level = []
        for (lo, hi), cube in zip(active, corners):
            error = costs * (hi - lo) ** 2
            if min(cache[q] for q in cube) - error.sum() >= -(tol**2):
                excluded += float(np.prod(hi - lo))
                continue
            j = error.argmax()
            mid = lo.copy()
            mid[j] = (lo[j] + hi[j]) / 2
            end = hi.copy()
            end[j] = mid[j]
            if mid[j] in (lo[j], hi[j]):
                return _result(best, cache[best], len(cache), tol, "unresolved", excluded)
            next_level.extend([(lo, end), (mid, hi)])
        active = next_level
    q = (np.array(best) + 0.5) % 1 - 0.5
    value = cache[best]
    spent = 0
    if refine and value < -(tol**2):
        q, value, spent = _polish(model, q, value, budget - len(cache))
    return _result(
        q, value, len(cache) + spent, tol, "unresolved" if active else "bounded_float", excluded
    )
