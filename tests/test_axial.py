from pathlib import Path

import numpy as np
import pytest

from offpath import from_phonopy, load_phonopy
from offpath.aliasing import SourceGrid, source_matrix
from offpath.axial import axial_report, axial_vectors, circular_trace, site_audit


def test_independent_rotation_of_degenerate_basis():
    e = np.zeros((6, 2), complex)
    e[[0, 2], 0] = [1, 1j]
    e[[3, 5], 1] = [1, -1j]
    e /= np.sqrt(2)
    u = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    expected = [[0, -1, 0], [0, 1, 0]]
    np.testing.assert_allclose(circular_trace(e), expected)
    np.testing.assert_allclose(circular_trace(e @ u), expected)
    with pytest.raises(ValueError):
        circular_trace(e * 2)
    with pytest.raises(ValueError):
        circular_trace(e[:4])


def test_spectral_moment_includes_every_band():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(2, 9, 9))
    d = a[0] + 1j * a[1]
    d += d.conj().T
    values, e = np.linalg.eigh(d)
    weights = np.array([circular_trace(x[:, None]) for x in e.T])
    np.testing.assert_allclose(weights.sum(0), 0, atol=1e-14)
    b = axial_vectors(d.reshape(3, 3, 3, 3)[range(3), :, range(3), :].imag)
    np.testing.assert_allclose(np.einsum("i,ijk->jk", values, weights), 2 * b, atol=1e-13)


def test_skew_floor_and_rank():
    blocks = np.zeros((3, 3, 3))
    assert axial_report(blocks)["one_axis_error"] is None
    blocks[0] = np.eye(3)
    blocks[1, 2, 1] = blocks[2, 1, 2] = 2
    assert axial_report(blocks)["one_axis_error"] == 0
    assert axial_report(blocks, floor=1)["one_axis_error"] is None
    for bad in [blocks.astype(complex), [], [np.eye(4)], np.full_like(blocks, np.nan)]:
        with pytest.raises(ValueError):
            axial_report(bad)


@pytest.mark.parametrize("mp", [149, 2951, 5229])
def test_phonopy_real_and_reciprocal_norms(mp):
    pytest.importorskip("phonopy")
    p = load_phonopy(Path(__file__).resolve().parents[1] / f"data/examples/{mp}.yaml.xz")
    d = from_phonopy(p).matrices(SourceGrid(source_matrix(p)).points)
    for i, site in enumerate(site_audit(p)):
        sel = slice(3 * i, 3 * i + 3)
        block = d[:, sel, sel]
        ratio = np.linalg.norm(block.imag) / np.linalg.norm(block)
        assert site["skew_fraction"] == pytest.approx(ratio, abs=1e-11)
        if mp == 149:
            assert site["one_axis_error"] == pytest.approx(np.sqrt(2 / 3))
            assert site["two_axis_error"] == pytest.approx(1 / np.sqrt(3))
