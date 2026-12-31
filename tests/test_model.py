"""Exact controls and numerical search invariants."""

import numpy as np
import pytest

from offpath import Model, path_scan, search, square, symmetry_path


def test_identical_dispersion_and_off_line_witness():
    a, b = square(False), square()
    for (_, u), (_, v) in symmetry_path(b):
        q = np.linspace(u, v, 1501)
        np.testing.assert_allclose(a.lowest(q), b.lowest(q), atol=2e-15)
    assert a.lowest([1 / 3, 1 / 6]) == pytest.approx(1)
    assert b.lowest([1 / 3, 1 / 6]) == pytest.approx(-1 / 8)


def test_polynomial_on_random_points():
    q = np.random.default_rng(42).uniform(-2, 2, (1003, 2))
    u, v = np.cos(q.T * 2 * np.pi)
    expected = 1 + (u + v) ** 2 / 4 - 2 * (1 - u * u) * (1 - v * v) * (u - v) ** 2
    np.testing.assert_allclose(square().lowest(q), expected, atol=4e-15)


def test_interval_and_sample_have_different_semantics():
    m = square()
    assert path_scan(m, 0.1).status == "no_sample_hit"
    hit = search(m, 0.1)
    assert hit.status == "witness"
    assert hit.frequency_thz == pytest.approx(-np.sqrt(5 / 27), abs=1e-6)
    assert search(square(False), 0.1).status == "bounded_float"


@pytest.mark.parametrize("budget", [1, 2, 7, 9, 47, 83, 127, 256, 513, 1000])
def test_search_respects_budget(budget):
    hit = search(square(), 0.1, budget=budget)
    assert 0 < hit.samples <= budget
    assert 0 <= hit.excluded_fraction <= 1
    # The square root is ill-conditioned at zero. Compare in the eigenvalue units.
    f = hit.frequency_thz
    assert f * abs(f) == pytest.approx(square().lowest(hit.q), abs=3e-15)
    assert hit.status in ("witness", "unresolved")


def test_no_budget_no_clear_claim():
    assert search(square(False), 0.1, budget=1).status == "unresolved"


@pytest.mark.parametrize("tol", [-1, np.nan, np.inf])
def test_invalid_threshold(tol):
    with pytest.raises(ValueError):
        search(square(), tol)


@pytest.mark.parametrize(
    "r,c",
    [
        ([[1]], [[[2]]]),
        ([[1], [-1]], [[[2]], [[3]]]),
        ([[1.5], [-1.5]], [[[2]], [[2]]]),
        ([[0], [0]], [[[1]], [[1]]]),
        ([[0]], [[[0, 1], [0, 0]]]),
        ([[0]], [[[np.inf]]]),
        ([[0]], [[[1j]]]),
        ([[0]], [[1]]),
    ],
)
def test_invalid_fourier_models(r, c):
    with pytest.raises(ValueError):
        Model(r, c)


def test_simple_acoustic_chain():
    m = Model([[0], [1], [-1]], [[[2]], [[-1]], [[-1]]])
    assert search(m, 0.1).status == "bounded_float"
    assert search(m, 0, budget=16).status == "unresolved"
    assert m.lowest([0.5]) == pytest.approx(4)


def test_eigenvector_periodicity():
    a = np.array([[0, 0.3], [0.2, 0]])
    m = Model([[-1], [0], [1]], [a.T, np.eye(2), a])
    x, v = m.mode([0.328])
    np.testing.assert_allclose(m.matrices([1.328]) @ v, x * v, atol=2e-15)
    np.testing.assert_allclose(m.matrices([-0.328]), m.matrices([0.328]).conj())
