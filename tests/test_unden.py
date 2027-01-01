"""Independent forward and inverse checks on nine-site occupancy models."""

from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import unden

    return unden


def test_selections_and_finite_sample(model):
    q, n = model.sample()
    assert n == 483
    p, d = model.homogeneous(q)
    r = model.binomial(3, p) * d
    np.testing.assert_allclose(r / r.sum(), np.array(q, float), atol=2e-15, rtol=0)
    assert model.independent_bound(q) == pytest.approx(6.857350467201765)
    assert max(d) == pytest.approx(model.independent_bound(q))
    bounds = model.adverse(q, n)
    for x, y in zip(model.adverse(q), bounds, strict=True):
        assert np.exp(
            -n * (x * np.log(x / y) + (1 - x) * np.log((1 - x) / (1 - y)))
        ) == pytest.approx(0.05 / 4)
    assert model.independent_bound(bounds) > 3.825
    finite, latent = model.prediction_floor(bounds, 1.7)
    assert finite > 0.404 and latent > 1.123


def test_unequal_bond_probabilities(model):
    for sites in product((0.07, 0.2, 0.55, 0.88), repeat=3):
        q = np.array([1.0])
        for p in sites:
            q = np.convolve(q, [1 - p, p])
        for gain in product([1.0, 2.0], repeat=4):
            observed = q * gain
            assert (
                model.independent_bound(observed / observed.sum())
                <= max(gain) / min(gain) + 1e-14
            )


def test_exact_support_by_exhaustion(model):
    q, _ = model.sample()
    # Enumerate all C(10,4) bases of the four marginal constraints.
    table = np.array(
        [
            [comb(3, k) * comb(6, t - k) / comb(9, t) if t >= k else 0 for t in range(10)]
            for k in range(4)
        ]
    )
    contrasts = []
    for support in combinations(range(10), 4):
        w = np.linalg.solve(table[:, support], np.array(q, float))
        if min(w) >= -1e-12:
            joint = table[:, support] * w
            conditional = (joint @ np.array(support)) / joint.sum(axis=1) - np.arange(4)
            contrasts.append(conditional[3] - conditional[0])
    endpoints = list(model.finite_mixtures(q))
    assert [t for t, _ in endpoints] == [Fraction(131, 3500), Fraction(107, 2100)]
    np.testing.assert_allclose(
        [float(model.contrast(q, t)) for t, _ in endpoints],
        [min(contrasts), max(contrasts)],
        rtol=0,
        atol=1e-12,
    )


def test_local_mixture_sharpness(model):
    q, _ = model.sample()
    a, b, c = map(float, model.moments(q))
    for fourth, law in model.local_mixtures(q):
        for power, moment in enumerate([1, a, b, c, float(fourth)]):
            assert sum(float(w) * float(p) ** power for p, w in law) == pytest.approx(
                moment, abs=2e-15
            )
    low, high = [float(model.contrast(q, t)) for t, _ in model.local_mixtures(q)]
    assert low == pytest.approx(4.005753489)
    assert high == pytest.approx(4.884993176)


def test_recover_selection_and_contrast_floor(model):
    rng = np.random.default_rng(92)
    for _ in range(20):
        gains = rng.uniform(1, 2, 4)
        law = rng.dirichlet(np.ones(10))
        finite = np.zeros((4, 7))
        for t, w in enumerate(law):
            for k in range(max(t - 6, 0), min(t, 3) + 1):
                finite[k, t - k] += w * comb(3, k) * comb(6, t - k) / comb(9, t)
        sites = rng.uniform(0.01, 0.99, len(law))
        latent = sum(
            w * np.outer(model.binomial(3, p), model.binomial(6, p))
            for w, p in zip(law, sites, strict=True)
        )
        for index, h in enumerate([finite, latent]):
            sectors = h.sum(axis=1)
            y = h @ np.arange(7) / sectors
            q = gains * sectors
            q /= q.sum()
            fit, ratio = model.calibrate(q, y)
            np.testing.assert_allclose(fit, sectors, rtol=1e-12)
            np.testing.assert_allclose(ratio, gains / min(gains), rtol=1e-12)
            assert y[3] - y[0] >= model.prediction_floor(q, 2)[index] - 1e-12
    with pytest.raises(ValueError):
        model.calibrate([0.25] * 4, [0, 1, 1, 1])
