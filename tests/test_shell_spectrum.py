"""Independent checks for the spectral tests and their explicit failure cases."""

from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import odmr
    import shell_spectrum

    return shell_spectrum, odmr


def test_three_point_convexity_and_two_defects(model):
    m, _ = model
    for level in (0.03, 0.4, 0.6):
        t, w = m.matched(level)
        y = np.cos(m.pi * m.OUTER * t)
        assert np.all(np.diff(y) < 0) and y[-1] > 0
        assert np.all(w[[0, 2]] > 0)
        np.testing.assert_allclose(w @ np.log(y), 0, atol=1e-14)
        k, ell = m.PAIRS.T
        matrix = level ** k[:, None] * y ** (ell - 2 * k)[:, None]
        np.testing.assert_allclose(matrix, m.response(t), atol=1e-14)
        assert np.min((matrix @ w)[m.BAD]) > 0
        np.testing.assert_allclose((matrix @ w)[~m.BAD], 0, atol=1e-14)
    with pytest.raises(ValueError):
        m.matched(0.7)
    t, w = m.matched()
    np.testing.assert_allclose(
        m.exchange() @ m.response(t) @ w, [0.0001552914, 0.0000845991], atol=1e-10
    )
    assert (m.response(t, 1) @ w)[~m.FLAG].mean() < -0.037


def test_filters_on_interior_points(model):
    m, _ = model
    rng = np.random.default_rng(1285)
    for rule, tensors in [(m.FIRST, [1]), (m.ALL, m.TENSORS)]:
        t, weights = np.array(rule).T
        bias, floor = m.envelope(rule, tensors)
        assert 9 / 512 * floor > 2 * bias
        assert np.count_nonzero(m.FLAG) == 26
        for tensor in tensors:
            for sigma, outer in rng.uniform([4.9, 13.98], [5.1, 14.02], (4, 2)):
                out = m.response(t * 0.001, tensor, sigma, outer) @ weights
                assert np.max(abs(out[~m.FLAG])) <= bias
                assert np.min(out[m.FLAG]) >= floor
                assert np.min(m.exchange() @ out) > bias


def test_polygon_integrals_against_gauss_legendre(model):
    _, m = model
    x = m.CARRIER + np.array([-141.0, -124.0, -5.0, 30.0, 31.0, 83.0, 194.0])
    y = np.array([-0.5, 0.5, 3.0, 1.0, 1.2, 0.3, -0.1])
    z, w = np.polynomial.legendre.leggauss(32)
    f = x[:-1, None] + np.diff(x)[:, None] * (1 + z) / 2
    a = w * np.diff(x)[:, None] * np.interp(f, x, y)
    expected = [
        np.sum(a * np.exp(2j * np.pi * n * (f - m.CARRIER) / m.A)) / a.sum() for n in (1, 3)
    ]
    np.testing.assert_allclose(m.fourier(x, y), expected, atol=2e-14, rtol=0)
    np.testing.assert_allclose(m.subtract(x, 2 * x + 5, 5, "line"), 0, atol=1e-8)
    with pytest.raises(ValueError):
        m.fourier(x, -y)


def test_published_statistics_and_locked_outcomes(model):
    _, m = model
    rows = list(m.read())
    assert len(rows) == 28
    gaps = np.diff(next(r[8:] for r in rows if r[1] == 1))
    np.testing.assert_allclose(gaps, [128, 122, 129], atol=0.005)
    predicted = np.diff(m.quartet(*np.array(m.lines(3)).T, centroid=True))
    assert np.max(abs(gaps - m.A)) < 10 < np.max(abs(gaps - predicted))
    assert abs(m.spin(0.5)[0]) < 1e-6
    for fig, field in ((2, 0.472), (3, 0.4721), (3, 0.473)):
        lower = min(np.hypot(*r[4:6]) for r in rows if r[:2] == [fig, 0.5])
        full, lost = np.max([m.relaxed_limits(0.5, t, field) for t in range(1, 5)], axis=0)
        assert full < 0.14 < lost < 0.194 and lower > 0.224
        low = min(np.hypot(*r[4:6]) for r in rows if r[:2] == [fig, 0.25])
        cap = max(m.relaxed_limits(0.25, t, field)[1] for t in range(1, 5))
        assert (low > cap) == (fig == 2)


def test_source_fingerprint(model, tmp_path):
    _, m = model
    source = tmp_path / "fake.pdf"
    source.write_bytes(b"PDF")
    with pytest.raises(ValueError, match="pinned"):
        list(m.traces(source))
