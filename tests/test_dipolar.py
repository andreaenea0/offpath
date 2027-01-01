"""Direct finite spin, site and angle checks independent of the Fourier formulas."""

from itertools import permutations, product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def dp(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import dipolar

    return dipolar


def test_trace_factor():
    x = np.array([[0, 1], [1, 0]]) / 2
    y = np.array([[0, -1j], [1j, 0]]) / 2
    z = np.diag([1, -1]) / 2

    def lift(op, i):
        return np.kron(np.kron(np.eye(2**i), op), np.eye(2 ** (2 - i)))

    d = np.array([[0, -3, 5], [-3, 0, 9], [5, 9, 0]])
    h = sum(
        d[i, j] * coeff * lift(op, i) @ lift(op, j)
        for i in range(3)
        for j in range(i)
        for coeff, op in [(1, z), (-0.5, x), (-0.5, y)]
    )
    energies, vec = np.linalg.eigh(h)
    mx = sum(lift(x, i) for i in range(3))
    strengths = abs(vec.conj().T @ mx @ vec) ** 2
    freq = energies[:, None] - energies
    assert np.average(freq**2, weights=strengths) == pytest.approx(9 * (d**2).sum() / 48)


@pytest.mark.parametrize("cutoff", [7, 8])
def test_direct_geometry_and_mixture(dp, cutoff):
    i, j, k = np.indices((4, 4, 4))
    x = (-1) ** (j + k)
    ell = (-1) ** (i + j + k)
    patterns = np.array([(x, x), (ell, ell), (ell, -ell), (1 - 2 * (i // 2), 1 - 2 * (j // 2))])
    for step, sites in zip([-1, 1], patterns.transpose(1, 0, 2, 3, 4), strict=True):
        assert np.all(sites.mean(axis=(1, 2, 3)) == 0)
        t = sites + sum(np.roll(sites, step, axis=p) for p in (1, 2, 3))
        assert np.all(t[0] == 0) and np.all(t[1:] != 0)

    axes = np.eye(3)
    body = np.array([(1, a, b) for a, b in product([-1, 1], repeat=2)]) / np.sqrt(3)
    generic = np.array([2, -3, 7]) / np.sqrt(62)
    rotations = [
        m
        for p in permutations(axes)
        for signs in product([-1, 1], repeat=3)
        if np.linalg.det(m := p * np.array(signs)) > 0
    ]
    directions = np.vstack((axes, body, rotations @ generic))
    # Enumerate primitive translations with both origins. Count occupied
    # pairs directly, including both signs of each relative displacement.
    shifts = np.array(list(product(range(-5, 6), repeat=3)))
    lattice = shifts @ (2 - 2 * axes)
    h = (patterns + 1) / 2
    sums = np.zeros((5, len(directions)))
    for src, dst in product(range(2), repeat=2):
        for shift, r in zip(shifts, lattice + dst - src, strict=True):
            t = r @ r
            if not 0 < t <= cutoff**2:
                continue
            remote = np.roll(h[:, dst], -shift, axis=(1, 2, 3))
            pairs = np.mean(h[:, src] * remote, axis=(1, 2, 3))
            kernel = (8 / t) ** 3 * (1 - 3 * (directions @ r) ** 2 / t) ** 2
            sums += np.outer(np.r_[0.5, pairs], kernel)
    sums[1:] = 2 * sums[1:] - sums[0]
    result = dp.lattice(cutoff)
    expected = [result.pure, result.ordered(), result.plus, result.minus, result.quarter]
    components = np.array([[float(v.value) for v in pair] for pair in expected])
    direct = np.column_stack((sums[:, :3].mean(axis=1), sums[:, 3:7].mean(axis=1)))
    np.testing.assert_allclose(direct, components, atol=1e-12, rtol=0)
    # Solve the finite system directly, outside the interval code. Then
    # check a new angle after equal weighting of the 24 cubic rotations.
    p = np.linalg.solve(np.vstack((direct[2:].T, np.ones(3))), np.r_[direct[1], 1])
    averaged = sums[:, 7:].mean(axis=1)
    assert np.all(p > 0)
    assert averaged[1] == pytest.approx(p @ averaged[2:], abs=1e-12)


def test_infinite_bounds(dp):
    s = dp.lattice()
    assert all(a == b == 0 for a, b in s.layers[1::2])
    for c, lo, hi in [(-1, "-0.0334", "-0.0224"), (dp.CANCEL, "-0.03498", "-0.03497")]:
        ratio = s.bound(c) / (s.pure[1] + s.pure[0] * c)
        assert ratio.inside(lo, hi)
    a, b, q = dp.mixture(s)
    assert a.inside("0.48930", "0.48972")
    assert b.inside("0.38906", "0.38944")
    assert q.inside("0.12086", "0.12162")
    assert s.pure[0].error < dp.Q("0.000824")
    assert s.fcc_error < dp.Q("0.000197")


def test_every_corner_is_strictly_inside_and_close_to_upper_bound(dp):
    import dipolar_mimic

    dipolar_mimic.check()


def test_oblique_angles_and_layered_texture(dp):
    """Match finite sums at oblique angles without using the quartic reduction."""
    import pair_nmr

    i, j, k = np.indices((4, 4, 4))
    a = (-1) ** (j + k) * (1 - 2 * (((i + k) % 4) >= 2))
    b = (-1) ** (i + k) * (1 - 2 * (((j + k + 1) % 4) >= 2))
    for sites, step in [(a, -1), (b, 1)]:
        assert np.all(sites + sum(np.roll(sites, step, axis=p) for p in range(3)) == 0)

    xyz = pair_nmr.lattice(16)[:3].T
    cross = xyz[:, 0] % 2
    v = xyz - cross[:, None]
    shifts = (v.sum(axis=1)[:, None] - 2 * v) // 4
    patterns = []
    for period, sign in pair_nmr.STRIPES:
        layer = 1 - 2 * (np.arange(period) >= period // 2)
        # Each tetrahedron repeats at least three signs, for either polarity.
        assert not np.any(3 * layer + np.roll(layer, 1) == 0)
        corr = np.array([(layer * np.roll(layer, d)).mean() for d in range(period)])
        patterns.append(corr[shifts[:, 0] % period] * sign**cross)
    at = (np.indices(a.shape).reshape(3, -1).T + shifts[:, None]) % 4
    av, bv = (s[tuple(at.transpose(2, 0, 1))] for s in (a, b))
    same = ((av * a.ravel() + bv * b.ravel()) / 2).mean(axis=1)
    target = np.where(cross, (bv * a.ravel()).mean(axis=1), same)
    corr = np.vstack((target, patterns))
    t = (xyz**2).sum(axis=1)
    np.testing.assert_allclose(corr[:, t == 8].mean(axis=1), [-1 / 3, 511 / 512, 0, 0.5])

    rotations = [
        m
        for p in permutations(np.eye(3))
        for signs in product([-1, 1], repeat=3)
        if np.linalg.det(m := p * np.array(signs)) > 0
    ]

    def moments(direction):
        n = rotations @ (direction / np.linalg.norm(direction))
        kernels = (8 / t[:, None]) ** 3 * (1 - 3 * (xyz @ n.T) ** 2 / t[:, None]) ** 2
        return corr @ kernels

    pairs = np.array([moments(d).mean(axis=1) for d in ([1, 0, 0], [1, 1, 1])])
    weights = np.linalg.solve(np.vstack((pairs[:, 1:], np.ones(3))), np.r_[pairs[:, 0], 1])
    assert np.all(weights > 0)
    for direction in ([1, 2, 3], [-3, 1, 7], [5, -4, 1]):
        curves = moments(direction)
        residual = curves[0] - weights @ curves[1:]
        assert abs(residual.mean()) < 2e-12
        assert np.max(abs(residual)) > 0.01  # A single orientation still resolves the pair.
