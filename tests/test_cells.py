from math import gcd

import numpy as np
import pytest

from offpath import Crystal, Model
from offpath.cell import freeze, grid_order, kernel, smallest_cell


@pytest.mark.parametrize("n", range(1, 14))
def test_lattice_index_and_character(n):
    count = 0
    for m in grid_order(n):
        h, reps = kernel(m, n)
        count += 1 if n <= 2 else 2
        assert np.all(h @ np.asarray(m) % n == 0)
        assert round(np.linalg.det(h)) == n
        assert sorted((reps @ m % n).tolist()) == list(range(n))
    assert count == sum(
        gcd(n, a, b, c) == 1 for a in range(n) for b in range(n) for c in range(n)
    )


def test_nonprimitive_rejected():
    with pytest.raises(ValueError):
        kernel([2, 4, 0], 6)


def isolated_chain():
    s = Crystal(np.eye(3), np.zeros((1, 3)), np.ones(1), ("C",))
    return Model([[-1, 0, 0], [1, 0, 0]], [np.eye(3), np.eye(3)], s)


def test_frozen_wave_and_export(tmp_path):
    m = isolated_chain()
    assert smallest_cell(m, 0.5, max_index=1) is None
    f = smallest_cell(m, 0.5, amplitude=0.08)
    assert f.index == 2
    np.testing.assert_allclose(f.displacement.sum(axis=0), 0, atol=1e-14)
    assert np.linalg.norm(f.displacement[0]) == pytest.approx(0.08)
    target = tmp_path / "cell"
    f.write(target)
    xyz = [
        np.loadtxt(target / f"POSCAR.{name}", skiprows=8)
        for name in ("plus", "minus", "reference")
    ]
    np.testing.assert_allclose(xyz[0] + xyz[1], 2 * xyz[2], atol=1e-14)
    with pytest.raises(FileExistsError):
        f.write(target)


def test_mass_normalization():
    s = Crystal(np.eye(3), np.zeros((2, 3)), np.array([1.0, 4.0]), ("H", "He"))
    m = Model([[0, 0, 0]], [-np.ones((6, 6))], s)
    f = freeze(m, (0, 0, 0), 1)
    np.testing.assert_allclose(f.displacement[0], 2 * f.displacement[1])
