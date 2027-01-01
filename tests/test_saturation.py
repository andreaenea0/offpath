"""Independent checks for the saturation bounds on normalized harmonics and raw areas."""

from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import saturation

    return saturation


def test_endpoint_probabilities_and_invalid_sector(model):
    # Independent draw of each site probability from the two endpoints.
    p = np.array([0.41, 0.54, 0.58])
    interp = np.zeros(4)
    for vertex in product((0, 1), repeat=3):
        probability = np.prod(np.where(vertex, (p - 0.4) / 0.2, (0.6 - p) / 0.2))
        interp += probability * model.LAWS[4 - sum(vertex)]
    np.testing.assert_allclose(interp, model.sector_law(p), atol=1e-14, rtol=0)
    with pytest.raises(ValueError):
        model.sector_law([0.5, 0.5, 1.1])
    with pytest.raises(ValueError):
        model.strength_floor(model.TENSORS[1], 0.0)


def test_lorentzian_areas_through_the_saturation_range(model):
    rng = np.random.default_rng(746)
    for i, base in model.TENSORS.items():
        alternate = np.array(base) + [1, -1, 1, -1] * np.array(model.RADII[i])
        for tensor in (base, alternate):
            weights, phase, probs = model.sticks(tensor, 0.472)
            caps = model.ceiling(weights, phase, probs)
            assert caps[0] < 0.106 and caps.max() < 0.126
            np.testing.assert_allclose(probs @ weights, 1, rtol=0, atol=1e-14)
            # Direct formula with a new strength perturbation per line. Include
            # extreme power broadening far beyond the last finite grid boundary.
            for s in np.geomspace(1e-8, 1e9, 21):
                m = weights * rng.uniform(model.MIN_STRENGTH, 1, len(weights))
                for width in (0.0, 0.01, 4.0, 200.0, 2000.0):
                    height = s * m / (1 + s * m)
                    fwhm = 2 * width * np.sqrt(1 + s * m)
                    area = height * np.sqrt(1 + s * m)
                    amplitudes = area * phase * np.exp(-np.pi * fwhm / model.A)
                    assert np.all(abs(probs @ amplitudes) / (probs @ area) <= caps)


def test_power_holdout_covers_heterogeneous_rates(model):
    rng = np.random.default_rng(12)
    for _ in range(100):
        p = np.sort(np.exp(rng.uniform(-2, 3, 3)))
        gains = np.exp(rng.uniform(-5, 5, 21))
        rates = np.exp(rng.uniform(-5, 5, 21))
        area = p * ((1 / np.sqrt(1 + np.outer(p, rates))) @ gains)
        low, high = model.held_out_area(p, area[0], area[2])
        assert low <= area[1] <= high


def test_power_limits_and_failures(model):
    p = np.array([1.0, 4.0, 9.0])
    # A single saturation scale achieves the upper envelope.
    area = p / np.sqrt(1 + 0.6 * p)
    assert model.held_out_area(p, area[0], area[2])[1] == pytest.approx(area[1])
    # A mixture of limiting low- and high-power laws achieves the lower one.
    edge = 0.25 * p + 0.75 * np.sqrt(p)
    low, high = model.held_out_area(p, edge[0], edge[2])
    assert low == pytest.approx(edge[1])
    assert high == pytest.approx(2.74397736)
    for invalid in [(-1, 4, 9), (1, 5, 5), (1, 2, np.nan)]:
        with pytest.raises(ValueError):
            model.held_out_area(invalid, 1, 5)
    for impossible in [0, 2.9, 10, np.inf]:
        with pytest.raises(ValueError):
            model.held_out_area(p, 1, impossible)
