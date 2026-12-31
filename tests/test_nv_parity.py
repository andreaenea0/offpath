"""Independent geometry, spin and failure checks for the NV calculation."""

from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def nv(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import nv_parity

    return nv_parity


def test_real_space_sites(nv):
    # Enumerate distances from V rather than using differences of tetrahedral shifts.
    h = np.random.default_rng(42).integers(2, size=(4, 5, 6))
    basis = 2 * (1 - np.eye(3, dtype=int))
    grid = np.array(list(product(range(-3, 4), repeat=3)))
    for polarity, direction in product((1, -1), range(4)):
        nv_bond = polarity * np.ones(3, dtype=int)
        if direction:
            nv_bond -= polarity * basis[direction - 1]
        assert np.prod(nv_bond) == polarity
        r = grid @ basis - nv_bond
        radius2 = np.sum(r**2, axis=1)
        near = grid[(radius2 == 3) & np.any(grid != 0, axis=1)]
        outer = grid[(radius2 == 11) & (r @ (-nv_bond) == 3)]
        assert (len(near), len(outer)) == (3, 6)
        for expected, actual in zip(
            (near, outer), nv.shells(h, polarity, direction), strict=True
        ):
            for point in [(0, 0, 0), (3, 4, 5), (1, 2, 1)]:
                indices = (expected + point) % h.shape
                assert actual[point] == h[tuple(indices.T)].sum()


def test_one_direction_converse_and_parity_correction(nv):
    # Exhaust every binary field on a 2^3 torus, with periodic multiplicities.
    for bits in product(range(2), repeat=8):
        h = np.array(bits).reshape((2,) * 3)
        k, ell = nv.shells(h, 1, 0)
        t = h + k
        assert np.all(ell == 2 * k) == (np.ptp(t) == 0)
        parities = [(-1) ** nv.shells(h, 1, j)[0] for j in range(4)]
        correction = 2 * ((t == 0).mean() - (t == 4).mean())
        assert np.mean(parities) == 2 * h.mean() - 1 + correction
        check_violation_bounds(nv, h, 1)


def check_violation_bounds(nv, h, polarity):
    # Anchor all tetrahedra at vertex zero. Changing the erased vertex
    # translates this reference count without changing its distribution.
    t = h + sum(np.roll(h, -polarity, axis=axis) for axis in range(3))
    squared = ((t - 2) ** 2).sum()
    violations = np.count_nonzero(t != 2)
    all_extremes = 0
    for direction in range(4):
        k, ell = nv.shells(h, polarity, direction)
        reference = np.roll(t, polarity, axis=direction - 1) if direction else t
        np.testing.assert_array_equal(k + h, reference)
        g = ell - 2 * k
        extreme = (k == 0) | (k == 3)
        flags = extreme | (g != 0)
        # Clear the factor 1/2 and the common volume to use integer arithmetic.
        assert 2 * squared + ((2 * h - 1) * g).sum() == 8 * extreme.sum()
        assert extreme.sum() <= violations <= 4 * flags.sum()
        assert (flags.sum() == 0) == (violations == 0)
        all_extremes += extreme.sum()
    assert all_extremes == squared


def test_shell_bounds_with_distinct_sites_at_arbitrary_composition(nv):
    rng = np.random.default_rng(413)
    for fraction in (0, 0.05, 0.3, 0.5, 0.8, 1):
        h = (rng.random((5, 6, 8)) < fraction).astype(int)
        for polarity in (1, -1):
            check_violation_bounds(nv, h, polarity)


@pytest.mark.parametrize("n", (4, 8, 64))
def test_interfaces_and_alternating_layers_need_both_checks(nv, n):
    i = np.indices((n, 4, 4))[0]
    block = (i < n // 2).astype(int)
    k, ell = nv.shells(block, 1, 0)
    g = ell - 2 * k
    assert np.all(block + k != 2)
    np.testing.assert_array_equal(g, 2 * (np.roll(block, 1, axis=0) - block))
    assert n * np.count_nonzero(g) == 2 * block.size
    check_violation_bounds(nv, block, 1)

    alternating = i % 2
    k, ell = nv.shells(alternating, 1, 0)
    np.testing.assert_array_equal(k, 1 + alternating)
    assert np.all(alternating + k != 2)
    assert np.all(ell != 2 * k)
    check_violation_bounds(nv, alternating, 1)


def test_one_defect_on_a_nonuniform_stack(nv):
    rng = np.random.default_rng(81)
    i, j, k = np.indices((6,) * 3)
    stack = rng.integers(2, size=6)
    clean = (i + k + stack[(i + j) % 6]) % 2
    for sign, direction in product((1, -1), range(4)):
        first, outer = nv.shells(clean, sign, direction)
        assert np.all(first + clean == 2)
        np.testing.assert_array_equal(outer, 2 * first)
        h = clean.copy()
        old = int(sign == 1)
        h[tuple(rng.choice(np.argwhere(h == old)))] = 1 - old
        first, outer = nv.shells(h, sign, direction)
        np.testing.assert_array_equal(
            np.bincount(first.ravel(), minlength=4), [1, 109, 106, 0][::sign]
        )
        values, counts = np.unique(sign * (outer - 2 * first), return_counts=True)
        np.testing.assert_array_equal(values, [-1, 0, 2])
        np.testing.assert_array_equal(counts, [6, 207, 3])


def test_correlated_bath_and_selection_can_break_parity(nv):
    for sign, _, heavy, k, ell in nv.exchanged_shells():
        parity = (-1) ** k
        assert parity.mean() == -sign / 256
        bath = (parity * np.cos(np.pi * 14 / nv.SPLITTING_MHZ) ** ell).mean()
        assert bath == pytest.approx(-0.05086396638 if sign == 1 else -0.04422099656)
        if sign == 1:
            assert np.average(parity, weights=1 - 0.01 * heavy) > 0


def test_first_shell_spectrum_and_spin_populations(nv):
    assert nv.lines(0) == [(nv.carrier(), 1)]
    for k, t in product(range(4), nv.TENSORS):
        lines = nv.lines(k, t)
        assert lines == sorted(lines) and len(lines) == 4**k
        assert sum(weight for _, weight in lines) == pytest.approx(1)
        assert all(weight >= 0 for _, weight in lines)
    # The exact hyperfine eigenproblem generates weak satellites absent in
    # a diagonal model. Keep the signs of both Zeeman terms under regression.
    freq, weight = np.array(nv.lines(1)).T
    np.testing.assert_allclose(freq - nv.carrier(), [-66.02, -59.04, 59.42, 66.40], atol=0.005)
    np.testing.assert_allclose(weight, [0.49347, 0.00653, 0.00653, 0.49347], atol=5e-6)
    p = nv.ideal_check()
    result = np.array([nv.spin_bounds(p, t, 5) for t in nv.TENSORS])
    assert result[:, 0, 1].max() == pytest.approx(-0.00328610, abs=5e-9)
    assert result[:, 1, 0].min() == pytest.approx(0.00121174, abs=5e-9)
    for options in ({"flat": False}, {"sigma": 10}):
        lo, hi = nv.spin_bounds(p[1], 3, **options)
        assert lo < 0 < hi


def test_score_bound_and_invalid_inputs(nv):
    phase = np.linspace(-np.pi, np.pi, 256)
    value = nv.score(phase * nv.SPLITTING_MHZ / (2 * np.pi))
    assert np.max(abs(value)) <= 1
    assert np.all(1 - value <= 3 * phase**4 / 8 + 1e-14)
    for k in (-1, 4, 1.5):
        with pytest.raises(ValueError):
            nv.lines(k)
    with pytest.raises(ValueError):
        nv.lines(1, field_t=0)
    with pytest.raises(ValueError):
        nv.spin_bounds([1, 1, 0, 0])
    with pytest.raises(ValueError):
        nv.score(1, sigma=-1)
