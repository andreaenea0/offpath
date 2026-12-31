import itertools

import numpy as np
import pytest

from offpath import Model
from offpath.aliasing import PathLift, SourceGrid


@pytest.mark.parametrize(
    "s",
    [
        [[2, 0, 0], [0, 2, 0], [0, 0, 3]],
        [[-2, 1, -1], [1, 1, 1], [0, 0, 2]],
        [[3, 3, 0], [-1, 1, 0], [0, 0, 2]],
        [[1, 2, 3], [0, 1, 1], [0, 0, 1]],
        [[0, 0, 3], [0, 1, 1], [2, 1, 0]],
    ],
)
def test_dual_groups_and_character_orthogonality(s):
    grid = SourceGrid(s)
    n = abs(round(np.linalg.det(s)))
    brute = [
        r for r in itertools.product(range(n), repeat=3) if not np.any(np.array(s) @ r % n)
    ]
    assert grid.numerators.tolist() == [list(r) for r in brute]
    assert all(grid.contains(r, n) for r in brute)
    w = np.exp(2j * np.pi * grid.points @ grid.representatives.T)
    np.testing.assert_allclose(w @ w.conj().T, n * np.eye(n), atol=2e-13)


def test_matrix_extension_is_cardinal_and_real_in_fourier_space():
    a = np.array([[1.0, 2.0], [-2.0, 3.0]])
    model = Model([[-1, -1, 0], [1, 1, 0]], [a, a.T])
    grid = SourceGrid([[2, 1, 0], [0, 3, 0], [0, 1, 1]])
    for q in grid.points:
        np.testing.assert_allclose(grid.extension(model, q), model.matrices(q), atol=1e-12)
    minimum = min(model.lowest(grid.points))
    for q in np.random.default_rng(42).random((25, 3)):
        d = grid.extension(model, q)
        assert np.linalg.eigvalsh(d)[0] >= minimum - 1e-12
        np.testing.assert_allclose(d, grid.extension(model, -q).conj(), atol=1e-12)
        np.testing.assert_allclose(d, grid.extension(model, q + 1), atol=1e-12)


def test_explicit_alias_pair_and_strict_boundary():
    pytest.importorskip("flint")
    model = Model([[-1, 0, 0], [1, 0, 0]], [[[1]], [[1]]])
    grid = SourceGrid(np.eye(3, dtype=int))
    report = grid.report(model, 1, witness=([1, 0, 0], 2), prove=True)
    assert report["grid_status"] == "clear_extension"
    assert report["point"]["opposite_global_verdict_proved"]
    assert report["point"]["extension_thz"] == pytest.approx(2**0.5)
    twice = SourceGrid(np.diag([2, 1, 1]))
    report = twice.report(model, 1, witness=([-1, 0, 0], 2), prove=True)
    assert report["grid_status"] == "forced_hit" and report["point"]["pinned"]
    assert not report["point"]["opposite_global_verdict_proved"]
    equality = Model([[0, 0, 0]], [[[-1]]])
    assert grid.report(equality, 1, prove=True)["grid_status"] == "unresolved"


def test_perturbation_and_exact_path_enclosure():
    lift = PathLift([[0, 0, 2], [1, 1, 0], [1, 0, 1], [0, 1, 1]], [1, 1, -2], 8)
    assert lift.orders == (2, 4, 8, 8)
    assert lift.fixes(SourceGrid(np.diag([2, 2, 2])))
    assert not lift.fixes(SourceGrid(np.diag([5, 5, 5])))
    assert lift.gain([1 / 8, 1 / 8, -2 / 8]) == pytest.approx(1)
    rng = np.random.default_rng(9)
    q = rng.random((55, 3))
    exact = np.ones(len(q))
    for a, d in zip(lift.normals, lift.orders):
        exact *= (
            1 - np.abs(np.exp(2j * np.pi * np.outer(q @ a, np.arange(d))).mean(axis=1)) ** 2
        )
    np.testing.assert_allclose(lift.gain(q), exact, atol=1e-13)
    for shift in (0.0, 1e-11):
        u = [0.3, -0.3 + shift, 0.234]
        v = [0.2, -0.2, 0.22]
        bound = lift.path_bound([(("A", u), ("B", v))])
        assert (bound == 0) == (shift == 0)
        assert bound < 1e-19


@pytest.mark.parametrize("s", [np.zeros((3, 3), int), np.eye(3) * 0.5, [[1]]])
def test_invalid_lattice(s):
    with pytest.raises(ValueError):
        SourceGrid(s)


def test_reject_protected_target():
    with pytest.raises(ValueError, match="protected"):
        PathLift([[1, 1, 0]], [1, -1, 2], 7)
