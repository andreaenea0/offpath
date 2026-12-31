"""Independent small-box checks for integer lattice optimisation."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from offpath.aliasing import SourceGrid
from offpath.cli import main
from offpath.design import _catalogue, _shortest, design_cell, nested_cell

CD = [[1, 1, 0], [-1, 1, 0], [0, 0, 2]]


@pytest.mark.parametrize(
    "s,fixed,other",
    [
        (CD, 4, 0),
        (np.diag([2, 2, 2]), 8, 0),
        (np.diag([1, 1, 8]), 2, 3),
        (np.diag([1, 2, 4]), 4, 2),
        ([[2, 1, 0], [0, 2, 0], [0, 0, 1]], 2, 1),
        (np.diag([1, 1, 3]), 1, 1),
    ],
)
def test_parity(s, fixed, other):
    assert SourceGrid(s).parity() == {
        "self_inverse_points": fixed,
        "opposite_pairs": other,
        "odd_channel_blind": other == 0,
    }


@pytest.mark.parametrize("index,count", [(3, 13), (4, 35), (5, 31), (6, 91), (7, 57), (8, 155)])
def test_every_sublattice_against_direct_integer_membership(index, count):
    # For A below sigma_min > 0.8. Every H contains index * e1,
    # so the [-2n,2n] box suffices. No dual lattice in the oracle.
    a = np.array([[1.0, 0.125, 0], [0.0, 1, -0.25], [0, 0.125, 1]])
    assert np.linalg.svd(a, compute_uv=False).min() > 0.8
    vec = np.array(list(itertools.product(range(-2 * index, 2 * index + 1), repeat=3)))
    d = (vec @ a) ** 2
    vec = vec[np.argsort(d.sum(axis=1))[1:]]
    cells, keys, masks, _ = _catalogue(index)
    assert len(cells) == len(keys) == count
    dist, scale = _shortest(a, index, masks, count)
    for h, best in zip(cells, dist, strict=True):
        inv = np.rint(index * np.linalg.inv(h)).astype(int)
        assert np.array_equal(h @ inv, index * np.eye(3))
        v = vec[np.flatnonzero(np.all(vec @ inv % index == 0, axis=1))[0]]
        assert (v @ a) @ (v @ a) == best / scale**2


def test_skew_basis_and_prescribed_point():
    a = np.array([[5.1, -4.85, 0], [5.1, 4.85, 0], [-1.13, 0, 5.28]])
    free = design_cell(a, CD)
    locked = design_cell(a, CD, require=((2, 2, 1), 4))
    assert free["eligible"] == 28 and free["comparison"] == "longer"
    assert free["distance_angstrom"] == pytest.approx(10.2)
    assert locked["eligible"] == 1 and locked["comparison"] == "equal"
    assert locked["distance_angstrom"] == pytest.approx(9.7)
    assert SourceGrid(locked["matrix"]).contains([2, 2, 1], 4)
    u = np.array([[1, 0, 0], [-10, 1, 0], [1, 2, -1]])
    assert design_cell(a, u @ CD) == free
    with pytest.raises(ValueError, match="no eligible"):
        design_cell(a, CD, require=((1, 1, 1), 3))
    with pytest.raises(ValueError, match="singular"):
        design_cell(np.zeros((3, 3)), CD)
    with pytest.raises(ValueError, match="3 to 8"):
        design_cell(a, np.eye(3, dtype=int))


def test_design_cli(monkeypatch, capsys):
    pytest.importorskip("phonopy")
    file = Path(__file__).resolve().parents[1] / "data/examples/2951.yaml.xz"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "offpath",
            str(file),
            "--short-range",
            "--budget",
            "1",
            "--design-cell",
            "--include-q",
            "2",
            "2",
            "1",
            "4",
        ],
    )
    main()
    data = json.loads(capsys.readouterr().out)
    assert data["source"]["parity"]["odd_channel_blind"]
    assert data["design"]["comparison"] == "equal"
    assert data["design"]["required_q"] == [2, 2, 1, 4]
    assert data["design"]["retained_points"] == 2
    assert data["design"]["retain_all"]["index"] == 8


@pytest.mark.parametrize(
    "m,n,index", [((2, 2, 1), 4, 8), ((1, 1, 1), 3, 12), ((-1, 1, 0), 2, 4), ((4, 4, 2), 8, 8)]
)
def test_nested_cell(m, n, index):
    # The generated subgroup is a lower bound for any proposed joint cell.
    q = SourceGrid(CD)
    joint = SourceGrid(nested_cell(q, m, n))
    group = {
        tuple((row * n + shift * np.array(m) * q.index) % (n * q.index))
        for row in q.numerators
        for shift in range(n)
    }
    assert len(group) == joint.index == index
    assert all(joint.contains(t, n * q.index) for t in group)
