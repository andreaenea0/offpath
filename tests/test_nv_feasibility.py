"""Checks on site registration, the spin model and the finite RF survey."""

from itertools import combinations, product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import nv_feasibility

    return nv_feasibility


def test_registration(model, tmp_path):
    np.testing.assert_allclose(np.cross(*model.FRAME[:2]), model.FRAME[2])
    assert len(model.SITES) == 45 and len(model.SEEDS) == 12
    assert model.TARGET == [(0, 2, 2), (0, 4, 4), (2, 2, 4), (2, 4, 2)]
    for site in model.SITES:
        a = model.tensor(site)
        np.testing.assert_allclose(a, a.T, atol=1e-12)
        for p, r in model.ACTIONS:
            other = model.tensor(tuple(site[j] for j in p))
            np.testing.assert_allclose(other, r @ a @ r.T, atol=1e-12)
    # Check the distance / tensor mapping against independently rounded norms.
    sites = [(-2, 0, 2), (2, 2, 4), (-2, 2, 4), (0, 4, 4)]
    assert [model.distance(s) for s in sites] == [11, 11, 19, 19]
    np.testing.assert_allclose(
        [np.linalg.norm(model.tensor(s)[2]) for s in sites],
        [4.47475, 4.33959, 13.47613, 12.76162],
        atol=5e-6,
    )
    dummy = tmp_path / "nv.txt"
    dummy.write_bytes(b"")
    with pytest.raises(ValueError, match="expected NV-2"):
        model.verify(dummy)


def test_hamiltonian_direct_product(model):
    # Independent full-matrix assembly in SI units for the direct dipoles.
    from nv_parity import _embed

    dims = [3, 2, 2, 2]
    sites = [(2, 2, 4), (-2, 0, 2)]
    xyz = [(0, 0, 0), *sites]
    g = [-4.316e6, 10.705e6, 10.705e6]  # Hz/T
    a = [np.diag([3.65, 3.65, 3.03]), *map(model.tensor, sites)]
    s, *n = [_embed(dims, i) for i in range(len(dims))]
    h = 2870.0 * (s[2] @ s[2]).astype(complex)
    for i, b in enumerate(model.FIELD):
        h += 28.02495 * b * s[i]
        for j in range(len(n)):
            h -= b * g[j] * 1e-9 * n[j][i]
            for k in range(3):
                h += a[j][i, k] * (s[i] @ n[j][k])
    for i, j in combinations(range(len(n)), 2):
        r = model.FRAME @ np.subtract(xyz[i], xyz[j]) * 3.567e-10 / 4
        d = np.linalg.norm(r)
        strength = 1e-7 * 6.62607015e-34 * g[i] * g[j] / d**3 / 1e6
        dot = sum(n[i][k] @ n[j][k] for k in range(3))
        v, w = (sum(q * t for q, t in zip(spin, r / d, strict=True)) for spin in (n[i], n[j]))
        h += strength * (dot - 3 * v @ w)
    result, rf = model.hamiltonian(sites)
    np.testing.assert_allclose(result, h, atol=2e-12, rtol=0)
    np.testing.assert_allclose(result, result.conj().T, atol=1e-12)
    shifted = model.hamiltonian(sites, (1.0, 3.0, 40.0))[0]
    np.testing.assert_allclose(shifted - result, rf, atol=1e-12)
    with pytest.raises(ValueError):
        model.hamiltonian([sites[0]] * 2)
    with pytest.raises(ValueError):
        model.hamiltonian([(1, 1, 1)])


def test_mirror_choice_and_area_bounds(model):
    # The mirror interchanges two wanted sites, but cuts the alternative tetrahedron.
    for a, b in [model.TARGET[2:], ((-2, 2, 4), (-2, 4, 2))]:
        np.testing.assert_allclose(model.transitions([a]), model.transitions([b]), atol=1e-10)
    np.testing.assert_allclose(
        [gap for _, _, gap in model.separation()], [1.801983, 0.285923, 0.101608], atol=1e-6
    )
    freq, strength = model.transitions(model.TARGET[1:] + [(4, 2, 2)])
    lo, hi = (model.weights((freq, strength), p) for p in (-0.02, 0.02))
    rng = np.random.default_rng(501)
    for _ in range(20):
        moved = freq + rng.uniform(-0.02, 0.02, size=freq.shape)
        areas = model.weights((moved, strength))
        assert np.all(lo <= areas) and np.all(areas <= hi)


def test_independent_lorentzian_widths(model):
    rng = np.random.default_rng(52)
    centre, width = model.CENTRES[2], model.WIDTHS[2]
    points = centre + width * np.array([-1.002, -0.5, 0, 0.4, 1.005])
    area = np.arange(1.0, 6.0)
    lo, hi = model.lorentzian((points, area), 0.02)
    for _ in range(100):
        half = rng.uniform(1e-8, 0.01, len(points))

        def cumulative(edge, half=half):
            return np.arctan((edge[:, None] - points) / half) / np.pi + 0.5

        actual = (
            cumulative(model.CENTRES + model.WIDTHS) - cumulative(model.CENTRES - model.WIDTHS)
        ) @ area
        assert np.all(lo <= actual) and np.all(actual <= hi + 1e-12)
    with pytest.raises(ValueError):
        model.lorentzian((points, area), -1)


def test_complete_survey(model):
    seen = set()
    for sites, truth in model.cases():
        seen.add(frozenset(sites))
        assert sum(truth) == len(set(sites) & set(model.TARGET))
        assert len(set(sites) - set(model.TARGET)) <= 1
    assert len(seen) == 16 * 42
    table = model.survey(widths=[0.02, 0.05])
    assert table.shape == (672, 5, 3)
    np.testing.assert_allclose(table[:, 1].min(0), [0.461847, 0.189892, 0.430494], atol=1e-6)
    assert np.count_nonzero(table[:, 2].min(1) <= 0) == 7
    assert table[:, 3].min() > 0.22
    assert np.count_nonzero(table[:, 4].min(1) <= 0) == 88
    # The decision must be stable at all corners of the reported error box.
    for sites, truth in list(model.cases())[::84]:
        base = model.weights(model.transitions(sites)) / model.calibration()
        for delta in product((-0.18, 0.18), repeat=4):
            np.testing.assert_array_equal(model.decode(base + delta), truth)


def test_guard_and_failures(model):
    x, b, c, _ = model.TARGET
    norm = model.calibration()
    guarded = model.weights(model.transitions([x, (2, 0, 2)])) / norm
    assert guarded[0] < 0.001 and guarded[3] > 2.96
    assert model.decode(guarded).sum() == 1
    wrong = model.weights(model.transitions([c, (2, 0, 2), (2, 2, 0)])) / norm
    assert model.decode(wrong).sum() == 2  # truly one

    def perturb(site):
        return model.tensor(site) * (1.02 if site == b else 1)

    assert model.decode(model.weights(model.transitions([b, c])) / norm).sum() == 2
    shifted = model.weights(model.transitions([b, c], couplings=perturb)) / norm
    assert model.decode(shifted).sum() == 1
