"""Independent checks for Cartesian polarization and real-space mass disorder."""

import numpy as np
import pytest

from offpath import Model
from offpath.isotope import (
    axial,
    bond_weights,
    fold,
    moments_from_pairs,
    order,
    periodic,
    unfold,
)


def field():
    # Deliberately skew same-site force block on one directed bond.
    a = np.array([[0, 0, 2], [0, 0, 0], [-2, 0, 0.0]])
    b = np.diag([0.8, 0.4, -0.23])
    x = np.block([[a, b], [b.T, a.T]])
    k = np.diag([10, 11, 13, 10, 11, 13])
    return Model([[0, 0, 0], [1, 0, 0], [-1, 0, 0]], [k, x, x.T])


def test_sign_and_calibration():
    m = field()
    q = [0.25, 0, 0]
    h = m.matrices(q)
    np.testing.assert_allclose(axial(h[:3, :3]), [0, 8, 0], atol=1e-14)
    spectrum = unfold(h, [[1, -1]], 0.64)
    np.testing.assert_allclose(spectrum.weight, 1, atol=1e-13)
    np.testing.assert_allclose(
        spectrum.moments()[:, 1], [8 * 0.36, 8 * 0.36, 8 * (1 - 0.64**2)], atol=1e-12
    )
    assert order([[1, -1]]) == 1


@pytest.mark.parametrize("shape", [(1, 1, 1), (3, 2, 1), (4, 2, 2)])
def test_twisted_cell_and_spectral_closure(shape):
    m = field()
    q = np.array([0.127, 0.37, -0.31])
    cells = np.indices(shape).reshape(3, -1).T
    g = cells / np.asarray(shape)
    chars = np.exp(2j * np.pi * cells @ g.T)
    h = periodic(m, q, shape)
    np.testing.assert_allclose(h, fold(m.matrices(q + g), chars), atol=1e-12)
    rng = np.random.default_rng(42)
    for _ in range(4):
        t = rng.choice([-1, 1], shape + (2,))
        z = unfold(h, t.reshape(-1, 2), 0.73)
        np.testing.assert_allclose(z.weight.sum(), 6, atol=1e-12)
        for v in (z.angular, z.displacement, z.canonical):
            np.testing.assert_allclose(v.sum(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(z.moments(), moments_from_pairs(m, q, t, 0.73), atol=1e-11)
        # Reversing the wavevector flips the entire signed spectrum.
        rev = unfold(h.conj(), t.reshape(-1, 2), 0.73)
        np.testing.assert_allclose(
            z.broaden([2.0, 3.0], 0.4), -rev.broaden([2.0, 3.0], 0.4), atol=1e-12
        )


def test_coherent_texture_can_saturate_the_bound():
    # A alternates along the bond. B is constant on each row and alternates
    # between rows. Both sites have equal populations. C_A - C_B = -2.
    t = np.array([[[[1, 1]], [[1, -1]]], [[[-1, 1]], [[-1, -1]]]])
    spins = t.reshape(-1, 2)
    assert order(spins) == 0
    q = [0.25, 0, 0]
    m = field()
    h = periodic(m, q, (2, 2, 1))
    v = unfold(h, spins, 0.64).moments()
    np.testing.assert_allclose(v[:, 1], [-0.16, 0, -0.5184], atol=1e-11)
    np.testing.assert_allclose(v, moments_from_pairs(m, q, t, 0.64), atol=1e-11)
    assert abs(v[0, 1] / (8 * 0.36)) == pytest.approx(0.2 / (2 * 1.8))


def test_invalid_inputs_and_undefined_calibration():
    with pytest.raises(ValueError):
        unfold(np.eye(6), [[1, 0]], 0.5)
    with pytest.raises(ValueError):
        unfold(np.eye(6), [[1, -1]], 1.0)
    with pytest.raises(ValueError):
        fold([np.eye(6)] * 2, np.ones((2, 2)))
    with pytest.raises(ValueError):
        periodic(field(), [0, 0, 0], (1, 1, 0))
    with pytest.raises(ValueError):
        unfold(np.eye(6), [[1, -1]], 0.6).broaden([0], 0)
    with pytest.raises(ValueError):
        bond_weights(Model([[0, 0, 0]], [np.diag(range(6))]), [0, 0, 0])
    np.testing.assert_array_equal(bond_weights(field(), [0, 0, 0]), 0)
