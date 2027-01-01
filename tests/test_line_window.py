"""Independent checks for the frozen line-window protocol, without the source PDF."""

from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import line_window

    return line_window


def test_peak_is_local_and_area_is_signed(model, monkeypatch):
    # A larger peak lies outside the search region. Both edge strips are flat.
    # The negative triangle has area -10 and must reduce the denominator.
    x = np.array([-200, -130, -110, -90, -23, 7, 37, 45, 50, 55, 200])
    y = np.array([0, 0, -0.5, 0, 0, 1, 0, 0, 2, 0, 0])
    monkeypatch.setattr(model, "traces", lambda _: [(2, 0.5, 16100 + x, y + 3)])
    rows = list(model.extract(None))
    assert len(rows) == 4
    half = 131.14 / 6
    for row in rows:
        assert row[4:7] == [-200, 200, 7]
        assert row[7] == pytest.approx((2 * half - half**2 / 30) / (30 + 10 - 10))
        omega = np.pi * np.array([1.0, 0.5]) / 131.14
        transform = sum(
            mass * np.exp(1j * omega * center) * np.sinc(omega * width / (2 * np.pi)) ** 2
            for mass, center, width in [(-10, -110, 20), (30, 7, 30), (10, 50, 5)]
        )
        np.testing.assert_allclose(row[8:10], abs(transform) / 30, atol=1e-13, rtol=0)


def test_coincident_edges_and_zero_overlap(model):
    # Two sticks on a shared edge move simultaneously. A half-open convention
    # must not count both of them inside the unit band.
    table = model.event_table(np.arange(2.0), np.eye(2), [0, 1, 2, 3])
    np.testing.assert_array_equal(
        table,
        [
            [[0, 1], [0, 0], [0, 0]],
            [[1, 0], [0, 1], [0, 0]],
            [[0, 0], [1, 0], [0, 1]],
            [[0, 0], [0, 0], [1, 0]],
        ],
    )
    candidates = np.array([[0.5, 0.5], [1 / 3, 2 / 3]])
    assert model.ceiling(table, candidates) == pytest.approx(2 / 3)
    assert model.ceiling(table, np.array([[1.0, 0.0]])) == 1


def direct_masses(row, tensor, field):
    """Sample each open shift interval and integrate the transition matrices."""
    from nv_parity import transitions

    lo, hi, peak = row[4:7]
    left, right = peak - 131.14 / 6, peak + 131.14 / 6
    blocks = [transitions(k, tensor, field) for k in range(4)]
    freqs = np.concatenate([f.ravel() for f, _ in blocks])
    boundaries = np.unique(np.subtract.outer([lo, left, right, hi], freqs))
    shifts = (boundaries[:-1] + np.diff(boundaries) / 2)[:, None, None]

    def mass(a, b):
        result = []
        for f, w in blocks:
            shifted = f + shifts
            result.append((((shifted >= a) & (shifted < b)) * w).sum(axis=1).mean(axis=1))
        return np.array(result).T

    return mass(left, right), mass(lo, hi)


def support(residual, p, gain, mean_only):
    """Maximize band minus target times total without enumerating mixture vertices."""
    reward = np.maximum(residual, gain * residual)
    if not mean_only:
        q = 1 - p
        return (reward @ [q**3, 3 * q**2 * p, 3 * q * p**2, p**3]).max()

    # With a prescribed mean, the dual minimizes the value at 3p of
    # an affine majorant of (k, reward[k]). Try every slope breakpoint.
    k = np.arange(4)
    i, j = np.triu_indices(4, 1)
    slopes = (reward[:, j] - reward[:, i]) / (j - i)
    heights = reward[:, None, :] + slopes[:, :, None] * (3 * p - k)
    return heights.max(axis=2).min(axis=1).max()


@pytest.mark.parametrize("figure,field", [(2, 0.472), (3, 0.4721), (3, 0.473)])
@pytest.mark.parametrize("p", [0.25, 0.5])
def test_sharp_band_limits_and_frozen_decisions(model, figure, field, p):
    rows = [r for r in model.load() if r[:2] == [figure, p]]
    assert len(rows) == 4
    assert all(r[4:7] == rows[0][4:7] for r in rows)
    # Frequencies and signed area ranges read independently from the PDF form
    # streams with pypdf and integrated by piecewise polynomial antiderivatives.
    observed = {
        (2, 0.25): (-186, 214, 15, 0.496845, 0.500492),
        (2, 0.50): (-186, 214, 15, 0.501309, 0.502841),
        (3, 0.25): (-199, 201, -3, 0.439890, 0.444025),
        (3, 0.50): (-199.5, 200.5, -4.5, 0.437439, 0.446524),
    }[figure, p]
    fractions = [r[7] for r in rows]
    np.testing.assert_allclose(rows[0][4:7], observed[:3], atol=0.002, rtol=0)
    np.testing.assert_allclose(
        [min(fractions), max(fractions)], observed[3:], atol=1e-6, rtol=0
    )
    caps, limits = model.simple(rows[0], field)
    for tensor, bounds in enumerate(limits, 1):
        inside, total = direct_masses(rows[0], tensor, field)
        for value, (gain, relax) in zip(
            bounds, [(1.7, False), (1, True), (1.7, True)], strict=True
        ):
            # Both an upper certificate and a witness of near attainment.
            assert support(inside - (value + 1e-8) * total, p, gain, relax) < 1e-12
            assert support(inside - (value - 1e-8) * total, p, gain, relax) > 1e-10
    assert max(fractions) < limits[:, 1:].min()
    if p == 0.5:
        assert limits[:, 0].max() < 0.4 < min(fractions)
        assert np.all(np.array([r[8:10] for r in rows]) > caps)
    else:
        assert max(fractions) < limits[:, 0].min()
        assert np.all(np.array([r[8:10] for r in rows]) < caps)


def test_frozen_complete_spectrum_with_explicit_gaussian_shifts(model):
    from joint_harmonics import construct
    from nv_parity import transitions

    nodes, quadrature = np.polynomial.hermite.hermgauss(16)
    omega = np.pi * np.array([1, 0.5]) / 131.14
    for fig, field in [(2, 0.472), (3, 0.4721), (3, 0.473)]:
        sector = []
        for k in range(4):
            f, w = transitions(k, 1, field)
            sector.append((np.exp(1j * np.multiply.outer(omega, f)) * w).sum(1).mean(1))
        sector = np.array(sector)
        gains = np.array(list(product([1, 1.7], repeat=4))) * [1, 3, 3, 1]
        caps = abs(gains @ sector / gains.sum(axis=1, keepdims=True)).max(axis=0)
        row = next(r for r in model.load() if r[:2] == [fig, 0.5])
        np.testing.assert_allclose(caps, model.simple(row, field)[0], rtol=0, atol=1e-12)
        signal = np.average(sector, axis=0, weights=[1.7, 3, 5.1, 1])
        for original in model.read():
            if original[:2] != [fig, 0.5]:
                continue
            centers, weights = construct(original, field)
            shifts = centers[:, None] + np.sqrt(2) * 4 * nodes
            phases = np.exp(1j * np.multiply.outer(omega, shifts))
            kernel = (phases @ quadrature @ weights) / np.sqrt(np.pi)
            predicted = model.old_prediction(original, field)
            np.testing.assert_allclose(predicted, abs(signal * kernel), rtol=0, atol=1e-12)
            assert np.all(predicted < caps)
