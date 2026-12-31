from pathlib import Path

import numpy as np
import pytest

from offpath import from_phonopy, load_phonopy
from offpath.diamond import FCC, DiamondPlan

SI = Path(__file__).resolve().parents[1] / "data/examples/149.yaml.xz"


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
def test_cell_and_phase_convention(n):
    plan = DiamondPlan(n)
    size = 4 * n**3
    assert plan.target.index == size
    assert plan.sample.index == size // (3 if n % 3 == 0 else 2)
    np.testing.assert_array_equal(plan.sample.points, plan.target.points[plan.measured])
    lattice, plus = plan.structure(5.4, 0.01)
    _, minus = plan.structure(5.4, -0.01)
    np.testing.assert_allclose(lattice, plan.sample.matrix @ FCC * 2.7)
    np.testing.assert_allclose((plus - minus)[0], 0.02 * plan.direction)
    np.testing.assert_array_equal(plus[1:], minus[1:])
    # Direct character sum independent of the Cartesian FFT embedding.
    rng = np.random.default_rng(n)
    f, g = rng.normal(size=(2, *plus.shape))
    raw = (g - f).reshape(-1, 6) / 0.02
    phase = np.exp(-2j * np.pi * plan.sample.points @ plan.sample.representatives.T)
    np.testing.assert_allclose(plan.columns(f, g, 0.01), phase @ raw, atol=1e-9)
    np.testing.assert_allclose(plan.columns(f + 3.0, g + 3.0, 0.01), phase @ raw, atol=1e-9)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
def test_real_model_with_complex_intersite_phases(n):
    pytest.importorskip("phonopy")
    plan = DiamondPlan(n)
    d = from_phonopy(load_phonopy(SI)).matrices(plan.target.points)
    raw = plan.predict(d)
    np.testing.assert_allclose(plan.decode(raw, hermitian=False), d, atol=1e-10)
    np.testing.assert_allclose(plan.decode(raw), d, atol=1e-10)


@pytest.mark.parametrize("n", [2, 3, 6])
def test_projection_and_sharp_gain_on_noisy_columns(n):
    plan = DiamondPlan(n)
    rng = np.random.default_rng(n)
    f, g = rng.normal(size=(2, 2 * plan.sample.index, 3))
    raw = plan.columns(f, g, 0.01)
    d = plan.decode(raw)
    np.testing.assert_allclose(plan.decode(plan.predict(d)), d, atol=1e-10)
    np.testing.assert_allclose(d, d.conj().swapaxes(1, 2))
    sizes = np.unique(plan.count)
    assert (sizes[0], sizes[-1]) == (8 if n % 3 else 4, 24)
    for count in sizes:
        mask = plan.count == count
        measured = mask[plan.measured]
        np.testing.assert_allclose(
            np.linalg.norm(plan.predict(d)[measured]) ** 2,
            np.linalg.norm(d[mask]) ** 2 * count / 144,
        )


def test_diamond_input_validation():
    with pytest.raises(ValueError):
        DiamondPlan(0)
    p = DiamondPlan()
    with pytest.raises(ValueError):
        p.structure(-1, 0.01)
    with pytest.raises(ValueError):
        p.predict(np.zeros((16, 6, 6)))
    with pytest.raises(ValueError):
        p.decode(np.full((16, 6), np.nan))
    with pytest.raises(ValueError):
        p.columns(np.zeros((16, 3)), np.zeros((32, 3)), 0.01)
    with pytest.raises(ValueError):
        p.columns(np.ones((32, 3)) * 1j, np.ones((32, 3)), 0.01)


@pytest.mark.parametrize("n", [2, 3])
def test_export_raw_forces_to_phonopy(n, tmp_path):
    phonopy = pytest.importorskip("phonopy")
    p = DiamondPlan(n)
    f, g = np.random.default_rng(n).normal(size=(2, 2 * p.sample.index, 3))
    k = p.decode(p.columns(f, g, 0.01))
    model = p.to_phonopy(k, symbol="Si", lattice_constant=5.43, mass=28.0855)
    path = tmp_path / "model.yaml"
    model.save(path, settings={"force_constants": True})
    ph = phonopy.load(path, symmetrize_fc=False, is_nac=False)
    got = from_phonopy(ph).matrices(p.target.points)
    np.testing.assert_allclose(got, k * (ph.unit_conversion_factor**2 / 28.0855), atol=1e-9)
    bad = k.copy()
    bad[1, 0, 2] += 1
    with pytest.raises(ValueError, match="Hermitian"):
        p.to_phonopy(bad, symbol="Si", lattice_constant=5.43)
    bad[1, 2, 0] += 1
    bad[3, 0, 0] += 1
    with pytest.raises(ValueError, match="conjugate"):
        p.to_phonopy(bad, symbol="Si", lattice_constant=5.43)
