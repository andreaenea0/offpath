import json
import lzma
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from offpath.diamond import FCC, DiamondPlan
from offpath.mirrors import (
    MIRROR,
    PATH,
    fold,
    on_mirror,
    response,
    soften,
    stencil,
    witness,
)
from offpath.model import Model
from offpath.stability import (
    BONDS,
    FIRST,
    SECOND,
    Hessian,
    _check_positive,
    _patch,
    verify_vertex,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/stability"


def test_real_space_perturbations_match_closed_forms():
    q = np.random.default_rng(42).random((133, 3))
    d = 2 - 2 * np.cos(2 * np.pi * q @ BONDS.T)
    for coeff, values in [(FIRST, (d * d).sum(axis=1)), (SECOND, d.sum(axis=1) ** 2)]:
        actual = np.exp(2j * np.pi * q @ np.array(list(coeff)).T) @ list(coeff.values())
        np.testing.assert_allclose(actual, values, atol=2e-12)


@pytest.mark.parametrize("path,radius,probe", [(True, 21, PATH), (False, 14, MIRROR)])
def test_range_symmetry_and_gain(path, radius, probe):
    coeff, den = stencil(path=path)
    xyz = np.asarray(list(coeff)) @ FCC
    assert (xyz**2).sum(axis=1).max() == 4 * radius
    assert sum(coeff.values()) == 0
    q = np.random.default_rng(9).random((240, 3))
    poly = np.exp(2j * np.pi * q @ np.asarray(list(coeff)).T) @ list(coeff.values()) / den
    np.testing.assert_allclose(response(q, path=path), poly, atol=2e-13)
    _, _, m, n = probe
    assert response(np.array(m) / n, path=path) == pytest.approx(1)
    assert any(fold(m, n, path=path))
    for k in range(1, n):
        assert all(not any(fold(r, k, path=path)) for r in product(range(k), repeat=3))


def test_source_grids_and_standard_path():
    for n in (2, 3):
        mesh = DiamondPlan(n).target
        assert all(on_mirror(r, mesh.index) for r in mesh.numerators)
    # Conventional coordinates. The U|K jump is not a segment.
    g, x, u, k, l, w = np.array(
        [[0, 0, 0], [0, 1, 0], [0.25, 1, 0.25], [0.75, 0.75, 0], [0.5, 0.5, 0.5], [1, 0.5, 0]]
    )
    for a, b in [(g, x), (x, u), (k, g), (g, l), (l, w), (w, x)]:
        q = np.linspace(a, b, 203) @ FCC / 2
        assert np.max(response(q)) < 1e-24
    assert np.max(response(np.linspace(l, w, 203) @ FCC / 2, path=False)) > 1
    assert not on_mirror((1, 2, 4), 6)
    with pytest.raises(ValueError):
        fold((1, 2, 3), 0)


def test_seven_cell_identity():
    _, scale, m, n = PATH
    y = np.array(fold(m, n))
    # Every nonconstant character of this cell has exactly the same gain.
    np.testing.assert_array_equal(
        [n * (y @ np.roll(y, k)) for k in range(n)], [scale * (n - 1)] + [-scale] * (n - 1)
    )


@pytest.fixture(scope="module")
def silicon():
    pytest.importorskip("phonopy")
    from offpath import from_phonopy, load_phonopy

    return Hessian.from_model(
        from_phonopy(load_phonopy(ROOT / "data/cp2k/silicon/phonopy_params.yaml"))
    )


def test_certificate_and_tampering(silicon):
    pytest.importorskip("flint")
    with lzma.open(DATA / "si32-joint.json.xz") as f:
        record = json.load(f)
    assert verify_vertex(silicon, "joint", record) == 30
    g, scale, cells, basis = _patch(record)
    with pytest.raises(ArithmeticError, match="indefinite"):
        _check_positive(-g, scale, cells, basis)
    record["upper"][0][0] += 1
    with pytest.raises(ArithmeticError, match="coefficient"):
        verify_vertex(silicon, "joint", record)
    record["upper"][0][0] = 1.5
    with pytest.raises(ValueError):
        verify_vertex(silicon, "joint", record)


def test_two_sharp_edges_and_changed_model(silicon):
    model = silicon.model()
    for q, key in [([0.5, 0.5, 0.5], "L"), ([0, 0.5, 0.5], "X")]:
        d = 2 - 2 * np.cos(2 * np.pi * BONDS @ q)
        s = model.spectrum(q)[0]
        for name in (key, "joint"):
            a, b = map(float, silicon.vertices()[name])
            assert s == pytest.approx(a * (d @ d) + b * d.sum() ** 2, abs=1e-10)
    with pytest.raises(ValueError):
        Hessian.from_model(Model(model.r, model.c))


def test_stable_and_unstable_share_matrices(silicon):
    ref = silicon.model()
    twin = soften(ref, 30)
    for n in (2, 3):
        q = DiamondPlan(n).target.points
        np.testing.assert_allclose(twin.matrices(q), ref.matrices(q), atol=2e-11, rtol=0)
    assert witness(silicon) < 23
    assert witness(silicon, path=False) < 27
    assert twin.spectrum(np.array(PATH[2]) / 7)[0] < -7


def test_onset_vertex_and_negative_control(silicon):
    pytest.importorskip("flint")
    from fractions import Fraction

    sys.path.insert(0, str(ROOT / "research"))
    try:
        from onset import TESTS, Enclosure, excluded
    finally:
        sys.path.pop(0)
    enc = Enclosure(silicon)
    lo, hi, p = TESTS["si32"]
    assert enc.test(p, 10**6, Fraction(hi))
    assert not enc.test(p, 10**6, Fraction(lo))
    assert enc.test(p, 10**6, Fraction(lo), 0)
    assert not enc.test(p, 10**6, Fraction(hi), 0)
    assert not excluded((0, 0, 0), 1, Fraction(hi), enc.b)
    assert excluded((0, 0, 0), 64, Fraction(hi), enc.b)
    with pytest.raises(ArithmeticError, match="unresolved"):
        enc.prove(lo, hi, p, depth=1)
