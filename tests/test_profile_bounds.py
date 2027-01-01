"""Check the exploratory inequalities without relying on an optimizer."""

from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def profile(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import profile_bounds

    return profile_bounds


def test_equality_and_empty_events(profile):
    p = np.array([[0.25, 0.75]])
    z = np.zeros((1, 2))
    masses = np.ones((1, 2))
    assert np.isinf(profile.gain_floor(z, p, z))
    assert profile.gain_floor(z, p, masses) == 1
    assert profile.gain_floor(np.array([[0.5, -1]]), p, masses) == 6
    assert np.isinf(profile.gain_floor(-masses, p, masses))


def test_half_count_geometry(profile):
    v = profile.pair_vertices(0.6)
    assert np.all(v >= 0)
    np.testing.assert_allclose(v.sum(axis=1), 1)
    np.testing.assert_allclose(v @ np.arange(4), 1.5)
    assert np.max(v[:, 0] + v[:, 3]) == pytest.approx(0.7)
    # Independent grid in P0, P3. At each point and sign, no linear objective wins.
    p, q = np.indices((51, 51)).reshape(2, -1) / 100
    grid = np.array([p, 0.5 - 2 * p + q, 0.5 + p - 2 * q, q]).T
    grid = grid[(grid.min(axis=1) >= -1e-12) & (p + q <= 0.70000001)]
    dirs = np.array(list(product([-1, 0, 1], repeat=4)))
    assert np.all((grid @ dirs.T).max(axis=0) <= (v @ dirs.T).max(axis=0) + 1e-12)


def test_archived_scores_and_model(profile):
    scan, values, extra = profile.group(2, 0.5)
    assert min(values[:, 0] / values[:, 3]) == pytest.approx(6.4455508)
    np.testing.assert_allclose(
        extra[:, 1:8] @ profile.SHAPE[1],
        [0.00572957, 0.00570449, 0.00673733, 0.00669495],
        atol=2e-8,
    )
    model = next(profile.scenarios(0.472))
    np.testing.assert_allclose(model[1].sum(axis=0), 1)
    score, total = profile.score_mass(model, scan, profile.SHAPE)
    v = profile.weights(0.5, 1, True)
    bound = profile.ceiling(score, total, v)
    assert bound < 0.0002
    for target in (bound - 1e-6, bound + 1e-6):
        needed = profile.gain_floor(score - target * total, v, total)
        assert (needed < 1.7) == (target < bound)
    with pytest.raises(ValueError):
        profile.boundaries(-1, 1, 0, np.array([2]))


def test_step_function_by_direct_translation(profile):
    # Small, nondegenerate frequencies permit an independent midpoint calculation.
    f = np.array([-30.0, 0, 8, 90])
    model = f, np.eye(4)
    scan = (-200, 200, 7)
    r, w = profile.SHAPE
    s, t = profile.score_mass(model, scan, (r, w))
    edges = np.unique((np.r_[-200, 7 - r, 7 + r, 200][:, None] - f).ravel())
    x = f + (edges[:-1] + np.diff(edges) / 2)[:, None]
    keep = abs(x) < 200
    np.testing.assert_allclose(s, w[np.searchsorted(r, abs(x - 7))] * keep)
    np.testing.assert_allclose(t, keep)
