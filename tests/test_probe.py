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
