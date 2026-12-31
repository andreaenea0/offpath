"""Sign, units, convergence and reciprocal controls on the independent experiment."""

import runpy
from pathlib import Path

import numpy as np
import pytest

probe = runpy.run_path(str(Path(__file__).resolve().parents[1] / "research/probe.py"))


def test_complex_projection_sign_and_baseline():
    step = 0.01
    u = np.zeros((60, 3))
    u[28, 2] = 1
    u[48, 2] = -1
    offset = np.ones_like(u) * 0.0007
    f = step * u / probe["HA_BOHR"]
    raw, local = probe["channel"](offset - f, offset + f, step)
    np.testing.assert_allclose(raw, u, atol=1e-14)
    np.testing.assert_allclose(local, [0, 0, -1j * np.sqrt(3)], atol=1e-14)


def test_discard_nonconverged_and_incomplete():
    record = (probe["ARCHIVE"] / "600_1_10.txt").read_text()
    assert probe["parse"](record).shape == (60, 3)
    for broken in [
        record + record,
        record.replace("SCF run converged", "SCF run NOT converged"),
        record.replace("FORCES|     60", "FORCES|     59"),
    ]:
        with pytest.raises(ValueError):
            probe["parse"](broken)


def test_force_transcripts_reproduce_odd_channel():
    pytest.importorskip("phonopy")
    tables = probe["replay"](probe["ARCHIVE"])
    np.testing.assert_allclose(
        [t[2, 1].imag for t in tables], [0.323806, 0.323860, 0.323927, 0.321786], atol=2e-6
    )
    for table in (tables[1], tables[3]):
        assert abs(table[2, 1].imag + table[1, 2].imag) < 0.003


def test_axial_obstruction_and_optimal_fit(monkeypatch):
    folder = Path(__file__).resolve().parents[1] / "research"
    monkeypatch.syspath_prepend(str(folder))
    from prediction import axial, mismatch

    rng = np.random.default_rng(145)
    a, b = [1j * rng.normal(size=(3, 3)) for _ in range(2)]
    u, v = axial(a), axial(b)
    fixed, free = mismatch(u, v)
    assert 0 < free <= fixed < 1
    # Fit the three free amplitudes directly as a separate oracle.
    ratio = 4 / (3 * np.sqrt(3))
    basis = np.vstack([np.eye(3), ratio * np.eye(3)])
    z = np.hstack([u, v])
    fit = np.linalg.lstsq(basis, z, rcond=None)[0]
    assert fixed == pytest.approx(np.linalg.norm(z - basis @ fit) / np.linalg.norm(z))
    # The free scalar model is equivalent to varying the left singular vector.
    t = np.linspace(0, np.pi, 10001)
    residual = np.outer(np.cos(t), u) + np.outer(np.sin(t), v)
    assert free == pytest.approx(
        np.linalg.norm(residual, axis=1).min() / np.linalg.norm(z), abs=1e-6
    )
    for sign in [1, -1]:
        q = np.linalg.qr(rng.normal(size=(3, 3)))[0] * sign
        np.testing.assert_allclose(
            mismatch(axial(q @ a @ q.T), axial(q @ b @ q.T)), [fixed, free], atol=1e-13
        )
    np.testing.assert_allclose(mismatch(u, ratio * u), 0, atol=1e-13)


def test_prespecified_component_and_unselected_column(monkeypatch):
    pytest.importorskip("phonopy")
    folder = Path(__file__).resolve().parents[1] / "research"
    monkeypatch.syspath_prepend(str(folder))
    from prediction import ARCHIVE, HOLDOUT, POINT, axial, columns, mismatch

    for cutoff, expected in ((600, (0.250974, 0.251115)), (900, (0.251003, 0.250998))):
        block, defect = columns(HOLDOUT, POINT, 4, cutoff)
        np.testing.assert_allclose(
            [block[2, -2].imag, -block[1, -1].imag], expected, atol=1e-6, rtol=0
        )
        assert -0.115 < block[0, -2].imag < -0.112
        if cutoff == 600:
            assert defect[0] > 0.25
        else:
            assert defect[1] < 0.01
            old, _ = columns(ARCHIVE, (1, 1, 1), 3, cutoff)
            fixed, free = mismatch(axial(old), axial(block))
            assert 0.15 < free < fixed < 0.30
