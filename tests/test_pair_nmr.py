"""Cross-check the proof against explicit directions, phases and site patterns."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def pn(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import pair_nmr

    return pair_nmr


def direct_geometry(radius):
    # Enumerate primitive translations, including A→B offsets, independently.
    cell = np.array(list(product(range(-5, 6), repeat=3)))
    r = cell @ (2 - 2 * np.eye(3, dtype=int))
    xyz = np.vstack([r, r + 1])
    i = np.tile(cell[:, 0], 2)
    cross = np.repeat([False, True], len(r))
    t = (xyz**2).sum(axis=1)
    keep = (t > 0) & (t <= radius**2)
    xyz, i, cross, t = (col[keep] for col in (xyz, i, cross, t))
    axes = np.eye(3)
    body = np.array([(1, a, b) for a, b in product((-1, 1), repeat=2)]) / np.sqrt(3)
    factors = (1 - 3 * (xyz @ np.vstack((axes, body)).T) ** 2 / t[:, None]) ** 2
    a = (8 / t) ** 3 * factors[:, :3].mean(axis=1)
    b = (8 / t) ** 3 * factors[:, 3:].mean(axis=1)
    return xyz, i, cross, t, a, b


@pytest.mark.parametrize("radius", [7, 8])
def test_direct_phases_and_stripes(pn, radius):
    xyz, i, cross, t, a, b = direct_geometry(radius)
    rows = pn.lattice(radius)
    assert set(map(tuple, xyz)) == set(map(tuple, rows[:3].T))
    n = 8
    (d, real, imag), rounding, _ = pn.symbol(rows, n)
    w = a - 0.04065 * b - (t == 8)
    points = np.array(list(product(range(n + 1), repeat=3)))
    phase = np.exp(1j * np.pi * (points @ xyz.T) / (2 * n))
    direct_d = phase[:, ~cross] @ w[~cross]
    direct_f = phase[:, cross] @ w[cross]
    error = abs(d.ravel() / pn.W - direct_d) + abs((real + 1j * imag).ravel() / pn.W - direct_f)
    assert error.max() < float(rounding)
    assert abs(direct_f.imag).max() > 0.1

    pairs = pn.stripes(rows, radius)
    for (period, sign), (fa, fb) in zip(pn.STRIPES, pairs, strict=True):
        s = 1 - 2 * (np.arange(period) >= period // 2)
        corr = np.array([(s * np.roll(s, step)).mean() for step in i]) * sign**cross
        assert corr[t == 8].mean() == 1 - 2 / period
        assert float(fa.value) == pytest.approx(corr @ a, abs=len(i) / pn.W)
        assert float(fb.value) == pytest.approx(corr @ b, abs=len(i) / pn.W)


def test_dyadic_table(pn):
    n = pn.GRID
    tab, width = pn.cosine_table(n)
    exact = pn.TRIG_SCALE * np.cos(np.pi * np.arange(4 * n) / (2 * n))
    assert np.min(exact - tab) > -1e-6
    assert np.max(exact - tab) <= width + 1e-6
    with pytest.raises(ValueError):
        pn.cosine_table(7)


def test_full_infinite_lattice(pn):
    rows = pn.lattice(pn.RADIUS)
    proof = pn.certificate(rows, pn.RADIUS, pn.GRID)
    assert proof.intercept < pn.INTERCEPT == Q("5.96")
    assert proof.reference.inside("10.04", "10.07")
    assert proof.rounding < Q("0.000155")
    assert proof.interpolation < Q("0.020462")
    assert proof.omitted < Q("0.006996")
    patterns = pn.stripes(rows, pn.RADIUS)
    expected = [("2.322", "-92.293"), ("-3.817", "49.707"), ("3.862", "82.710")]
    for pair, printed in zip(patterns, expected, strict=True):
        for v, decimal in zip(pair, printed, strict=True):
            assert abs(v.value - Q(decimal)) + v.error < Q("0.008")
    weights, rho = pn.match(patterns)
    assert all(w.inside("0.18", "0.43") for w in weights)
    assert rho.inside("0.48099", "0.48588")


def test_mixed_fraction_and_asymmetric_sublattices(pn):
    i, j, k = np.indices((4, 4, 4))
    cells = np.array([i == 0, (i + j + k) % 4 < 2], dtype=int)
    p = Q(int(cells.sum()), cells.size)
    assert p == Q(3, 8)
    mixed = 0
    for cell, step in zip(cells, [1, -1], strict=True):
        tetra = np.array([cell] + [np.roll(cell, step, axis) for axis in range(3)])
        count = tetra.sum(axis=0) - tetra
        mixed += np.count_nonzero((count == 1) | (count == 2))
    inferred = pn.rho_floor(p, Q(mixed, 4 * cells.size))
    s = (cells - float(p)) / np.sqrt(float(p * (1 - p)))
    xyz, _, cross, t, a, b = direct_geometry(7)
    observed = []
    normalized = []
    for r, odd in zip(xyz, cross, strict=True):
        u = r - int(odd)
        shift = tuple((u.sum() - 2 * u) // 4)
        src = slice(1) if odd else slice(None)
        dst = slice(1, 2) if odd else slice(None)
        for field, out in [(cells, observed), (s, normalized)]:
            remote = np.roll(field[dst], shift, axis=(1, 2, 3))
            out.append((field[src] * remote).mean())
    assert np.mean(np.array(normalized)[t == 8]) == pytest.approx(float(inferred))
    for kernel in (a, b):
        direct = (kernel @ observed) / float(p)
        corrected = float(p) * kernel.sum() + float(1 - p) * (kernel @ normalized)
        assert direct == pytest.approx(corrected)
    assert pn.fractional_floor("0.5", "0.55") > Q("0.0635")
    assert pn.fractional_floor("0.25", "0.6") > 3 * Q("0.123")
    assert pn.fractional_floor("0.25", "0") < 0
