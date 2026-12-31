"""Independent moment checks on a synthetic, positive, four-cell parent."""

import numpy as np
import pytest

from offpath.circular import _second, missing_band, projection, recover
from offpath.isotope import fold, order


def parent(seed, offset=8):
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    k = m.T.conj() @ m + offset * np.eye(6)
    return (k + np.roll(k.conj(), (3, 3), (0, 1))) / 2


def observed(k, spins, phase, axis):
    s = np.where(spins.ravel() > 0, 1, 0.8).repeat(3)
    y, v = np.linalg.eigh(s[:, None] * k * s)
    u = (s[:, None] * v).reshape(len(spins), 6, -1).sum(axis=0) / np.sqrt(len(spins))
    return y, abs((projection(phase, axis) @ u).T) ** 2


@pytest.mark.parametrize("axis,phase", [(0, 0.3), (1, -2.0), (2, 0.0)])
def test_twins_missing_lines_and_width(axis, phase):
    h = np.stack([parent(i) for i in range(4)])
    k = fold(h, np.fft.ifft(np.eye(4)) * 4)
    t = np.array([[1, 1], [-1, -1], [1, -1], [1, -1]])
    y, w = observed(k, t, phase, axis)
    z, v = observed(k, t[[0, 3, 2, 1], ::-1], phase, axis)
    np.testing.assert_allclose(z, y, atol=1e-12)
    np.testing.assert_allclose(v, w[:, ::-1], atol=1e-12)
    args = (h[0], 0.64, phase)
    eta = order(t)
    assert recover(*args, y, w, axis=axis) == pytest.approx(eta, abs=1e-11)
    assert recover(*args, z, v, axis=axis) == pytest.approx(-eta, abs=1e-11)
    for i in range(len(y)):
        keep = np.arange(len(y)) != i
        bounds = missing_band(*args, y[keep], w[keep], None, 0.5, axis=axis)
        np.testing.assert_allclose(bounds, eta, atol=1e-10, rtol=0)
    for start in range(0, len(y) - 3, 3):
        keep = np.ones(len(y), bool)
        keep[start : start + 4] = False
        band = (np.sqrt(y[start]) - 1e-9, np.sqrt(y[start + 3]) + 1e-9)
        p, q = missing_band(*args, y[keep], w[keep], None, 0.5, axis=axis)
        a, b = missing_band(*args, y[keep], w[keep], band, 0.5, axis=axis)
        assert p - 1e-10 <= a <= eta + 1e-10 and eta - 1e-10 <= b <= q + 1e-10


def test_extremal_measures_and_zero_contrast():
    # Mass 2 and mean 3. Point mass attains 18. Equal masses at 1 and 5 attain 26.
    assert _second(1, 5, 2, 6) == (18, 26)
    with pytest.raises(ValueError):
        _second(1, 5, 2, 11)
    with pytest.raises(ValueError, match="without missing weight"):
        _second(0, np.inf, 0, 1)
    with pytest.raises(ValueError, match="contrast"):
        recover(np.eye(6), 0.75, 0.3, [1], [[0, 0]])


def test_wrong_symmetry_missing_scale_and_unstable_modes():
    k = parent(1)
    args = (k, 0.64, 0.9)
    with pytest.raises(ValueError, match="inversion"):
        recover(k + np.diag(np.arange(6)), *args[1:], [1], [[0, 0]])
    with pytest.raises(ValueError, match="positive definite"):
        recover(-k, *args[1:], [1], [[0, 0]])
    with pytest.raises(ValueError, match="positive squared"):
        recover(*args, [0], [[0, 0]])
    with pytest.raises(ValueError, match="nonnegative"):
        recover(*args, [1], [[0, -1]])
    with pytest.raises(ValueError, match="inside"):
        missing_band(*args, [4.2], [[0.1, 0]], (2, 3), 0.5)
    with pytest.raises(ValueError, match="exceed"):
        missing_band(*args, [1], [[3, 4]], None, 0.5)


def test_folded_zero_mode_is_not_harmless():
    h = parent(3)
    # A translated acoustic block with an exact kernel outside the observed sector.
    gamma = np.kron([[1, -1], [-1, 1]], np.eye(3))
    k = fold(np.stack([h, gamma]), [[1, 1], [1, -1]])
    t = np.array([[1, 1], [-1, 1]])
    y, w = observed(k, t, 0.3, 1)
    np.testing.assert_allclose(y[:3], 0, atol=1e-12)
    np.testing.assert_allclose(w[:3], 0, atol=1e-24)
    # Even though the missing modes are dark, dropping them biases the inverse moment.
    assert abs(recover(h, 0.64, 0.3, y[3:], w[3:]) - order(t)) > 1e-4
