"""Independent atomic phase sums for the two tetrahedral contrast rules."""

import numpy as np
import pytest

from offpath.thermal import EIGHT, SEVEN

GAIN = (13.00335483507 - 12) / (13.00335483507 + 12)


def direct(rule, positions, probabilities):
    return np.exp(2j * np.pi * (rule.transfers @ positions.T)) @ probabilities


@pytest.mark.parametrize("rule", (SEVEN, EIGHT))
def test_off_center_skew_displacements_and_inversion(rule):
    # Conventional diamond cell, each atom sampled from a different skew law.
    fcc = 0.5 * np.array([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]])
    sites = np.vstack([fcc, fcc + 0.25]).repeat(3, axis=0)
    rng = np.random.default_rng(744)
    for _ in range(50):
        weights = rng.dirichlet(np.ones(len(sites)))
        displacement = rng.exponential(0.008, sites.shape) - 0.005
        # The raw moment includes each site's nonzero mean and all four projections.
        phases = 2 * np.pi * (rule.transfers[0] @ displacement.T)
        cap = (phases**rule.power @ weights).mean()
        b = weights[:12].sum() - weights[12:].sum()
        data = direct(rule, sites + displacement, weights)
        twin = direct(rule, 0.25 - sites - displacement, weights)
        lo, hi = rule.interval(data, moment=cap)
        assert lo <= b <= hi
        np.testing.assert_allclose(rule.interval(twin, moment=cap), [-hi, -lo], atol=1e-14)
        lo, hi = rule.interval((data + twin) / 2, moment=cap)
        assert lo <= 0 <= hi


@pytest.mark.parametrize(
    ("rule", "n", "error"), [(SEVEN, 432, 3.32e-5), (EIGHT, 1024, 1.83e-5)]
)
def test_unique_count_with_aligned_complex_noise(rule, n, error):
    gradient = {1: 1 + 1j, 3: 1 - 1j, 0: 1j}
    direction = np.sign(rule.weights) * np.array([gradient[k % 4] for k in rule.orders])
    perturbation = (error * direction / abs(direction))[:, None]
    options = {"moment": rule.moment_cap(0.04), "error": error, "sites": n, "gain": GAIN}
    for count in (0, n // 4 - 1, n // 4, n // 4 + 1, n // 2):
        weights = np.array([count, n // 2 - count]) / 12
        weights += np.array([n // 2 - count, count]) / 13.00335483507
        data = direct(rule, np.array([[0.0] * 3, [0.25] * 3]), weights / weights.sum())
        delta = rule.estimate(data + perturbation) - rule.estimate(data)
        assert delta == pytest.approx(error * rule.noise, abs=1e-15)
        for sign in (-1, 1):
            assert rule.counts(data + sign * perturbation, **options) == (count, n // 2 - count)


def test_one_direction_does_not_cancel_drift():
    # Silently replacing the four directions by four copies of 111 is unsafe.
    w = np.array([0.5, 0.5])
    data = direct(EIGHT, np.array([[0.0] * 3, [0.25] * 3]) + 0.002, w)
    cap = EIGHT.moment_cap(0.04)
    lo, hi = EIGHT.interval(data, moment=cap)
    assert lo < 0 < hi
    lo, hi = EIGHT.interval(np.repeat(data[:, :1], 4, axis=1), moment=cap)
    assert lo > 0 or hi < 0


def test_invalid_or_inconclusive_inputs():
    f = np.zeros((6, 4), dtype=complex)
    assert EIGHT.counts(f, moment=0.1, error=0, sites=1024, gain=GAIN) is None
    with pytest.raises(ValueError, match="no compatible"):
        EIGHT.counts(f, moment=0, error=0, sites=2, gain=GAIN)
    for bad in (f[:, 0], f.T, f + np.nan, f + 1.01j):
        with pytest.raises(ValueError):
            EIGHT.interval(bad, moment=0)
    for bad in (-1, np.inf, np.nan):
        with pytest.raises(ValueError):
            EIGHT.interval(f, moment=bad)
        with pytest.raises(ValueError):
            EIGHT.interval(f, moment=0, error=bad)
        with pytest.raises(ValueError):
            EIGHT.moment_cap(bad)
    for sites, gain in ((7, GAIN), (0, GAIN), (8, 0), (8, 1)):
        with pytest.raises(ValueError):
            EIGHT.counts(f, sites=sites, gain=gain, moment=0, error=0)
