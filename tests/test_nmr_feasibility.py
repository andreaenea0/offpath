"""Independent geometry and calibration checks for the seven-direction experiment."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def model():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
        import nmr_feasibility

        yield nmr_feasibility


@pytest.fixture(scope="module")
def sums(model):
    return model.lattice()


def seven(rotation):
    diagonals = [(1, i, j) for i, j in product((-1, 1), repeat=2)]
    directions = np.vstack((np.eye(3), np.array(diagonals) / np.sqrt(3)))
    return directions @ rotation.T


def rotate(axis, degrees):
    x, y, z = np.asarray(axis) / np.linalg.norm(axis)
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    a = np.deg2rad(degrees)
    return np.eye(3) + np.sin(a) * cross + (1 - np.cos(a)) * cross @ cross


@pytest.mark.parametrize("degrees", [0.1, 2, 45, 93, 171])
def test_powder_and_anisotropy(model, degrees):
    # Noncubic point distribution. Each of its bonds must average exactly to 4/5.
    bonds = np.array([[1.0, 0.0, 0.0], [-4, 2, 9], [1, 1, 1], [1, -3, 0]])
    bonds /= np.linalg.norm(bonds, axis=1, keepdims=True)
    for axis in ([1, 0, 0], [1, -1, 1], [2, 3, 7]):
        rot = rotate(axis, degrees)
        dirs = seven(rot)
        values = (1 - 3 * (dirs @ bonds.T) ** 2) ** 2
        np.testing.assert_allclose(
            0.4 * values[:3].mean(axis=0) + 0.6 * values[3:].mean(axis=0),
            0.8,
            atol=1e-14,
            rtol=0,
        )
        # Now use a cubic response and evaluate the integral and rotation separately.
        a, b = 0.7, 8.2
        m2 = b + (a - b) * (3 * np.sum(dirs**4, axis=1) - 1) / 2
        ar, br = m2[:3].mean(), m2[3:].mean()
        assert model.powder(ar, br) == pytest.approx(model.powder(a, b), abs=1e-13)
        ratio = (br - ar) / (b - a)
        assert ratio == pytest.approx(model.attenuation(rot), abs=1e-13)
        assert 0 <= 1 - ratio <= 10 / 3 * np.deg2rad(degrees) ** 2


def test_reference_and_identifiability(model, sums):
    widths, excess = model.historical(sums)
    np.testing.assert_allclose(widths, (1.3710, 3.4294, 3.8800), rtol=3e-5)
    assert 6.70 < excess < 6.71
    contrast, isotropic = model.drops(sums)
    assert contrast.inside("0.0224", "0.0334")
    assert isotropic.inside("0.0352", "0.0369")
    p, extra = model.equivalent(sums, sums.ordered())
    assert p.inside("0.48335", "0.48336")
    assert extra.error < extra.value
    a, b = (s.value for s in sums.pure)
    x, y = (s.value for s in sums.ordered())
    # Compare both angular coefficients in C/2 units using exact rational centres.
    assert 2 * p.value * a == a + x + extra.value
    assert 2 * p.value * b == b + y + extra.value
    rms = 1000 * (float(extra.value) * model.NOMINAL / 2) ** 0.5
    assert 97 < rms < 98


def test_budget_regimes(model, sums):
    for sign in (-1, 1):
        t = (11 + sign * np.sqrt(73)) / 24
        assert 12 * np.sqrt(t * (1 - t)) * abs(1 - 3 * t) < 7
    assert 0.0149 < model.powder_drift(4.889, 0.02) < 0.015
    for angle, expected in [(0, 0.04121), (2, 0.01453), (3, -0.01882)]:
        budget = model.Budget(0.002, 0.01, 0.01, 0.02, angle)
        assert budget.margin(sums) == pytest.approx(expected, abs=1e-5)
    for angle in [0, 73]:
        budget = model.Budget(0.002, 0.01, 0.01, 0.06, angle)
        assert budget.margin(sums, use_powder=True) == pytest.approx(0.01278, abs=1e-5)
    with pytest.raises(ValueError):
        model.Budget(0, -0.01, 0, 0, 0).margin(sums)


def test_independent_false_positives(model, sums):
    a, b = (float(s.value) * model.NOMINAL / 2 for s in sums.pure)
    c = 0.04065
    for rho in [Q(1, 2), Q(11, 20), Q(3, 5)]:
        target, rms, angle = model.false_positive(sums, rho)
        dirs = seven(rotate([1, 0, 0], angle))
        rotated = b + (a - b) * (3 * (dirs**4).sum(axis=1) - 1) / 2
        delta = rotated[:3].mean() - c * rotated[3:].mean() - (a - c * b)
        assert delta == pytest.approx(target, abs=1e-13)
        assert (rms / 1000) ** 2 * (1 - c) == pytest.approx(target, abs=1e-14)
