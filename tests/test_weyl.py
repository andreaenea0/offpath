"""Analytic cones with known orientation, including a nontrivial Schur chart."""

from dataclasses import replace

import numpy as np
import pytest

from offpath import Model
from offpath.weyl import flux, locate, octahedron


def cone(tilt=0.0, mix=False):
    # 6 I + sin(x) sigma_y + cos(y) (sigma_x + tilt I) + cos(z) sigma_z
    blocks = np.array([[[0, -1], [1, 0]], [[tilt, 1], [1, tilt]], [[1, 0], [0, -1]]]) / 2
    r = np.eye(3, dtype=int)
    h = np.concatenate(([6 * np.eye(2)], blocks, blocks.transpose(0, 2, 1)))
    if mix:
        # Put the crossing between bands two and three, with spectator modes.
        expanded = np.zeros((7, 4, 4))
        expanded[:, 1:3, 1:3] = h
        expanded[0, 0, 0], expanded[0, 3, 3] = 1, 11
        q = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
        h = q @ expanded @ q.T
    return Model(np.vstack(([0] * 3, r, -r)), h)


@pytest.mark.parametrize("mix", [False, True])
def test_local_orientation_and_tilt(mix):
    m = cone(1.25, mix)
    band = 1 + int(mix)
    z = locate(m, [0.005, 0.24, 0.26], band)
    np.testing.assert_allclose(z.point, [0, 0.25, 0.25], atol=1e-10)
    assert z.eigenvalue == pytest.approx(6) and z.chirality == -1
    assert z.tilt == pytest.approx(1.25)
    v, f = octahedron(2)
    assert len(v) == 66 and len(f) == 128
    assert np.all(np.linalg.det(v[f]) > 0)
    for sign in (-1, 1):
        a = m.matrices(sign * np.asarray(z.point) + 0.02 * v)
        assert flux(a, f, band)[0] == pytest.approx(-1)
        assert flux(a.conj(), f, band)[0] == pytest.approx(1)
        assert flux(a, f[:, ::-1], band)[0] == pytest.approx(1)


def test_basis_orientation():
    z = locate(cone(), [0.25, 0, 0.25], 1, basis=np.eye(3)[[1, 0, 2]])
    assert z.chirality == 1


@pytest.mark.parametrize("tilt,kind", [(0, "I"), (1, "unresolved"), (1.25, "II")])
@pytest.mark.parametrize("mix", [False, True])
def test_certificate(tilt, kind, mix):
    pytest.importorskip("flint")
    from offpath.weyl_proof import certify

    m = cone(tilt, mix)
    z = locate(m, [0.001, 0.252, 0.248], 1 + int(mix))
    proof = certify(m, replace(z, chirality=1, tilt=3.0))
    assert proof.chirality == -1 and proof.cone == kind and proof.contraction_bound < 1
    with pytest.raises(ArithmeticError):
        certify(m, replace(z, point=(0.01, 0.25, 0.25)))
    if mix:
        with pytest.raises(ArithmeticError):
            certify(m, replace(z, band=1))
    with pytest.raises(ValueError):
        certify(m, z, radius=0)


def test_reject_degeneracy_and_bad_input():
    v, f = octahedron()
    with pytest.raises(ArithmeticError):
        flux(np.zeros((len(v), 2, 2)), f, 1)
    with pytest.raises(ArithmeticError):
        locate(Model([[0, 0, 0]], [np.eye(2)]), [0, 0, 0], 1)
    with pytest.raises(ValueError):
        locate(cone(), [0, 0, 0], 2)
    with pytest.raises(ValueError):
        octahedron(-1)
    with pytest.raises(ValueError):
        flux(np.ones((len(v), 2, 2)) * 1j, f, 1)
