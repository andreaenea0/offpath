import sys
from pathlib import Path

import numpy as np
import pytest

from offpath.diamond import DiamondPlan

pytest.importorskip("phonopy")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "research"))
import matched

sys.path.pop(0)


def test_sampling_shape_and_input_checks():
    name = "siw"
    axis = 2
    expected = matched.job_input(name, axis, 10)
    r = (matched.STORE / name / "2_10.txt").read_text()
    with pytest.raises(ValueError, match="digest"):
        matched.verify(r, expected + "\n", 8)
    with pytest.raises(ValueError, match="converged"):
        matched.verify(r.replace("SCF run converged", "SCF run NOT converged"), expected, 8)
    with pytest.raises(AssertionError):
        matched.verify(r.replace("0.12500", "0.12400"), expected, 8)
    with pytest.raises(ValueError, match="forces"):
        matched.verify(r, expected, 9)


@pytest.mark.parametrize(
    "n,name,axis", [(2, "diamond", 111), (2, "diamond864", 111), (3, "third", "mix")]
)
def test_independent_fourier_transform_on_real_forces(n, name, axis):
    plan = DiamondPlan(n)
    f = []
    for step in (10, -10):
        record = (matched.STORE / name / f"{axis}_{step}.txt").read_text()
        f.append(matched.parse(record, atoms=2 * plan.sample.index))
    ph = matched.load_phonopy(matched.SILICON)
    stiffness = plan.columns(*f, 0.010) * matched.HA_BOHR
    y = stiffness * (ph.unit_conversion_factor**2 / ph.primitive.masses[0])
    direct = matched.readout(name)[axis][0].reshape(-1, 6)
    np.testing.assert_allclose(y, direct, atol=1e-10, rtol=0)


def test_si_column_holdout():
    plan = DiamondPlan()
    raw = matched.readout("diamond")[111][0].reshape(-1, 6)
    d = plan.decode(raw)
    expected = matched.readout("full")[2][0].reshape(-1, 6)
    missed = np.setdiff1d(np.arange(32), plan.measured)
    error = np.linalg.norm(d[missed, :, 2] - expected[missed]) / np.linalg.norm(
        expected[missed]
    )
    assert error == pytest.approx(0.00016188069, abs=1e-9)


def test_six_independently_displaced_columns():
    p = DiamondPlan(3)
    y = matched.readout("third")["mix"][0].reshape(-1, 6)
    d = p.decode(y)
    q = np.array([1, 2, 1]) / 3
    target = np.flatnonzero((p.target.points == q).all(axis=1)).item()
    assert target not in p.measured
    assert p.count[target] == 4
    direct = [matched.readout(name) for name in ("checka", "checkb")]
    reference = np.column_stack([site[j][0].ravel() for site in direct for j in range(3)])
    error = np.linalg.norm(d[target] - reference) / np.linalg.norm(reference)
    assert error == pytest.approx(0.000114303978, abs=1e-9)


@pytest.mark.parametrize("name,axis,n", [("diamond864", 111, 2), ("third", "mix", 3)])
def test_downloadable_force_models(name, axis, n):
    import phonopy

    from offpath import from_phonopy

    directory = matched.ARCHIVE / "silicon"
    if n == 3:
        directory /= "108"
    model = phonopy.load(directory / "phonopy_params.yaml", symmetrize_fc=False, is_nac=False)
    plan = DiamondPlan(n)
    response = matched.readout(name)[axis][0].reshape(-1, 6)
    obtained = from_phonopy(model).matrices(plan.target.points)
    np.testing.assert_allclose(obtained, plan.decode(response), atol=1e-9, rtol=0)


def test_matched_axes_and_profile_error():
    from offpath.axial import axial_vectors

    blocks = []
    for case in ("cd3", "cd4"):
        d = matched.readout(case)
        blocks.append(np.column_stack([d[axis][0][matched.SITE] for axis in range(3)]))
    rows = axial_vectors(np.imag(blocks))
    error = np.linalg.svd(rows, compute_uv=False)[1] / np.linalg.norm(rows)
    assert error == pytest.approx(0.199757464647, abs=1e-9)
    discrepancy = rows[1, 0] / (rows[0, 0] * 4 / (3 * np.sqrt(3))) - 1
    assert discrepancy == pytest.approx(0.068710322727, abs=1e-9)


@pytest.mark.parametrize(
    "name,j,expected_error,unexplained",
    [
        ("mirror864", 3, 0.0216540987, 0.998094101),
        ("mirror256", 2, 0.0293356030, 0.989411763),
        ("path864", 3, 0.0204621819, 0.970245052),
    ],
)
def test_scalar_and_softest_branch_disagree(name, j, expected_error, unexplained):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "research"))
    try:
        from mirrors import compare
    finally:
        sys.path.pop(0)
    rows = compare(name)
    _, _, error, scalar, remainder, predicted, measured = rows[0]
    assert error == pytest.approx(expected_error, abs=1e-8)
    assert rows[j - 1, 2] < 0.0002
    assert remainder == pytest.approx(unexplained, abs=1e-8)
    assert scalar < 0 < measured - predicted
