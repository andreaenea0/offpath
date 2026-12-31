"""Independent moment mixtures, sharp extremizers and failure checks."""

import numpy as np
import pytest

from offpath.orders import _minorant, gaussian, symmetric


def combine(a, b):
    return np.asarray(a) + np.array([-1j, 1j, -1j])[: len(a)] * np.asarray(b)


def test_single_attenuation_and_odd_phase():
    a, b = 0.52, 0.48
    data = combine(a * 0.98 ** np.array([1, 9]), b * 0.94 ** np.array([1, 9]))
    np.testing.assert_allclose(gaussian(*data), [0.04, 0.04], atol=2e-15, rtol=0)
    twin = data.conj() * np.array([-1j, 1j])
    np.testing.assert_allclose(gaussian(*twin), [-0.04, -0.04], atol=2e-15, rtol=0)
    with pytest.raises(ValueError):
        gaussian(*data.conj())


def test_positive_mixtures_with_complex_errors():
    rng = np.random.default_rng(515)
    for _ in range(120):
        m = rng.dirichlet(np.ones(18)).reshape(2, 9)
        b = m[0].sum() - m[1].sum()
        z = rng.uniform(0.3, 1, m.shape)
        gaussian_raw = [
            [(w * u**k).sum() for k in (1, 9, 25)] for w, u in zip(m, z, strict=True)
        ]
        angles = rng.uniform(-np.pi, np.pi, m.shape)
        even_raw = [
            [(w * np.cos(k * t)).sum() for k in (1, 3, 5)]
            for w, t in zip(m, angles, strict=True)
        ]
        eps = 1e-4
        noise = eps * np.exp(2j * np.pi * rng.random(3))
        for rows, rule, k in [
            (gaussian_raw, gaussian, 2),
            (even_raw, symmetric, 2),
            (even_raw, symmetric, 3),
        ]:
            data = (combine(*rows) + noise)[:k]
            lo, hi = rule(*data, error=eps)
            assert lo <= b <= hi


def test_symmetric_endpoints_attained():
    def measurements(c, w):
        return np.cos(np.outer([1, 3, 5], np.arccos(c))) @ w

    # Excess weight at pi/2 is invisible to every odd cosine.
    a = measurements([0.89, 1], [0.21, 0.26])
    b = measurements([0.78, 1], [0.09, 0.36])
    np.testing.assert_allclose(symmetric(*combine(a, b)), [-0.06, 0.1], atol=1e-12, rtol=0)
    x = measurements([0.87], [0.47])
    y = measurements([0.98], [0.45])
    np.testing.assert_allclose(symmetric(*combine(x, y)[:2]), [-0.06, 0.1], atol=1e-12, rtol=0)
    for split in (0, 0.04, 0.08):
        aa = measurements([0, 0.89, 1], [split, 0.21, 0.26])
        bb = measurements([0, 0.78, 1], [0.08 - split, 0.09, 0.36])
        np.testing.assert_allclose(combine(aa, bb), combine(a, b), atol=1e-14)


def test_three_order_majorant_factorization():
    z = np.linspace(-1, 1, 721)
    cosines = np.array([z, 4 * z**3 - 3 * z, 16 * z**5 - 20 * z**3 + 5 * z])
    for t in (0.5, 0.821, 0.97, 1):
        gap = 1 - _minorant(t) @ cosines
        h = (2 * t + 1) * z * z + (2 * t + 1) ** 2 * z + 2 * t * (t + 1) ** 2
        np.testing.assert_allclose(
            gap, (1 - z) * (z - t) ** 2 * h / (2 * t**3 * (1 + t) ** 2), atol=1e-13
        )
        assert np.min(gap) >= -1e-13


def test_two_sharp_extremizers_can_swap_masses():
    for ell in (0.2, 0.6, 0.98):
        c = sum(ell**k for k in range(9))
        x = 9 * (c - 1) / (8 * c)
        z = (c / 9) ** (1 / 8)
        kappa = x / z
        p = (1 - x) / (1 - ell)
        heavy = p * ell ** np.array([1, 9]) + 1 - p
        light = kappa * z ** np.array([1, 9])
        np.testing.assert_allclose(heavy, light, rtol=1e-12)
        data = combine(heavy, light) / (1 + kappa)
        limit = (1 - kappa) / (1 + kappa)
        np.testing.assert_allclose(gaussian(*data), [-limit, limit], atol=1e-13)


def test_invalid_and_zero_inputs():
    assert symmetric(0, 0, 0) == (-1, 1)
    assert gaussian(0, 0) == (-1, 1)
    for fn in (gaussian, symmetric):
        for bad in (np.nan, np.inf, 1.1):
            with pytest.raises(ValueError):
                fn(bad, 0.4)
        with pytest.raises(ValueError):
            fn(0.4, 0.4, error=-1)
        with pytest.raises(ValueError):
            fn(0.7 - 0.7j, 0.7 + 0.7j)
    with pytest.raises(ValueError):
        gaussian(0.3, 0)
