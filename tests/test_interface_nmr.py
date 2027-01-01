"""Verify the staggered interface rule against direct ordered-pair sums."""

from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def model():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
        import interface_nmr

        yield interface_nmr


def test_all_binary_steps(model):
    for n in range(1, 9):
        for f in product((0, 1), repeat=n):
            if not any(f):
                continue
            p = f * (lcm(n, 2) // n)
            t, v = model.power(p)
            for j in (1, 3, 5, 7, 9):
                a = sum((-1) ** i * x * p[(i + j) % len(p)] for i, x in enumerate(p))
                assert 2 * abs(a) <= j * v * sum(p)
                if j == 1:
                    assert 2 * a == t * sum(p)


def test_open_and_periodic(model):
    assert model.power([1, 1], False) == (1, 1)
    assert model.power([0, 1, 1], False) == (-1, 1)
    assert model.power([1, 1]) == (0, 0)
    assert model.power([1] * 12 + [0] * 12) == (Q(1, 6), Q(1, 6))
    assert model.power([1] * 11 + [0] * 11) == (0, Q(2, 11))
    assert model.power([1, Q(1, 2), 0, Q(1, 2)]) == (0, Q(1, 2))


def test_instrument_branches(model):
    for six in (False, True):
        k = model.readout(six)
        assert k.systematic < Q(".0047" if six else ".032")
        assert k.gain < (0.567 if six else 0.238)
        assert abs(k.estimate([4, 4, 4, 4], [7, 7])) == 0
        assert abs(k.estimate([1, 1, -1, -1], [1, -1])) == pytest.approx(k.gain)


def test_raw_directional_forward_model(model):
    # No staggered reduction here. Explicitly sum over directed bonds from
    # every origin in the real layer profile, for six independent fields.
    from layer_control import BODY, vectors

    p = np.array([0.92, 0.8, 0.69, 0.38, 0.07, 0.07, 0.19, 0.56])
    r = np.asarray(list(vectors(28)))
    xyz, t = r[:, :3], r[:, 3]
    fields = np.array([*BODY, (0, 1, 1), (0, 1, -1)], dtype=float)
    fields /= np.linalg.norm(fields, axis=1, keepdims=True)
    weights = (8 / t) ** 3 * (1 - 3 * (fields @ xyz.T) ** 2 / t) ** 2
    # Reverse all displacements on B origins.
    occ = sum(x * p[(i + (-1) ** i * xyz[:, 0]) % len(p)] for i, x in enumerate(p))
    moments = (weights @ occ) * model.unit(3.567, 10.705) * 1e-6 / p.sum()
    signed, total = model.power(p.tolist())
    for six in (False, True):
        k = model.readout(six, 28)
        estimate = k.estimate(moments[:4], moments[4:])
        assert abs(estimate - float(signed)) < float(total * k.systematic)
        # Compare with the exact finite-radius coefficient formula as well.
        _, b, z = model.kernels(28)
        corr = [np.dot((-1.0) ** np.arange(len(p)) * p, np.roll(p, -j)) for j in range(29)]
        direct = sum(
            c * (x - float(k.weight) * y)
            for c, x, y in zip(corr, b.coeff, z.coeff, strict=True)
        )
        assert estimate == pytest.approx(
            2 * direct / (model.SCALE * float(k.lead) * p.sum()), abs=1e-12, rel=0
        )


def test_direct_input_and_conflict(model):
    d = [5.0, 5.0, 4.0, 4.0]
    four = model.interface_interval(d, error=0.001)
    # Choose the face difference so both nominal estimates agree.
    y = model.readout(False).estimate(d)
    k = model.readout(True)
    step = (k.conversion * y - k.body_factor * 0.5) / k.face_factor
    six = model.interface_interval(d, [2.0 + step, 2.0], error=0.001)
    assert 0 < four[0] < six[0] < y < six[1] < four[1]
    assert six[1] - six[0] < 0.00122
    with pytest.raises(ValueError, match="inconsistent"):
        model.interface_interval(d, [5, 1], error=0.001)
    for bad in ([1, 1, 1], [1, 1, 1, -1], [1, np.nan, 1, 1]):
        with pytest.raises(ValueError):
            model.interface_interval(bad, error=0)
    with pytest.raises(ValueError):
        model.interface_interval(d, error=-1)


def test_example_with_six_calculated_moments(model):
    """Compute full line variances using the two origin classes for a 12+12 stack."""
    from itertools import islice

    from layer_control import BODY, vectors

    p = np.repeat([0.99, 0.00001], 12)
    fields = np.array([*BODY, (0, 1, 1), (0, 1, -1)], dtype=float)
    fields /= np.linalg.norm(fields, axis=1, keepdims=True)
    s = vectors(128)
    m = np.zeros(6)
    while len(r := np.array(list(islice(s, 20000)))):
        xyz, t = r[:, :3], r[:, 3]
        weights = (8 / t) ** 3 * (1 - 3 * (fields @ xyz.T) ** 2 / t) ** 2
        occ = sum(x * p[(i + (-1) ** i * xyz[:, 0]) % len(p)] for i, x in enumerate(p))
        m += (weights @ occ) * model.unit(3.567, 10.705) * 1e-6 / p.sum()
    values = [14.2054, 14.2054, 12.8289, 12.8289, 10.6845, 10.7048]
    np.testing.assert_array_equal(np.round(m, 4), values)
    a, b = model.interface_interval(values[:4], values[4:], error=0.001)
    assert 0.16437 < a < model.power(p.tolist())[0] < b < 0.16560
