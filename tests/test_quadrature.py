import numpy as np
import pytest

from offpath.cell import kernel
from offpath.quadrature import Quadrature, common_mesh


def test_coprime_nonorthogonal_cells():
    a, b = [kernel(q, n)[0] for q, n in [((1, 1, 1), 3), ((2, 2, 1), 4)]]
    mesh = common_mesh(a, b)
    assert mesh == common_mesh(b, a, b)
    assert len(mesh.weights) == 12
    assert all(x == y for x, y, z in mesh.numerators)
    for s, m in ((a, 4), (b, 3)):
        raw = mesh.fold(s)
        assert raw.weights == (1,) * m
        folded = mesh.fold(s, time_reversal=True)
        for t in [[1, -2, 3], [0, 0, 1], [1, 1, 0], [1, 0, 0]]:
            expected = np.cos(2 * np.pi * (mesh.points @ s.T @ t)).mean()
            actual = np.average(np.cos(2 * np.pi * (folded.points @ t)), weights=folded.weights)
            assert actual == pytest.approx(expected, abs=1e-14)
    with pytest.raises(ValueError, match="max_points"):
        common_mesh(a, b, max_points=11)
    with pytest.raises(ValueError, match="fibres"):
        common_mesh(a).fold(b)


def test_overlapping_subgroups_and_reduction():
    s = np.diag([2, 2, 1])
    t = np.diag([1, 2, 2])
    mesh = common_mesh(s, t)
    assert mesh == common_mesh(2 * np.eye(3, dtype=int))
    assert mesh.fold(s).weights == (1, 1)
    assert mesh.fold(t).weights == (1, 1)
    assert mesh.fold(2 * np.eye(3, dtype=int)) == Quadrature(((0, 0, 0),), 1, (1,))


@pytest.mark.parametrize(
    "rows,weights",
    [
        ([(0, 0, 0)] * 2, (1, 1)),
        ([(0, 0, 0), (1, 0, 0)], (1, 2)),
        ([(0, 0, 0), (1, 0, 0)], (1, 0)),
        ([(0, 0, 0), (2, 0, 0)], (1, 1)),
    ],
)
def test_reject_incomplete_or_invalid_fibres(rows, weights):
    with pytest.raises(ValueError):
        Quadrature(tuple(rows), 2, weights).fold(np.diag([2, 1, 1]))
