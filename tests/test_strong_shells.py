"""Direct spatial checks of the shell test, including anisotropy and count noise."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import strong_shells

    return strong_shells


def test_shell_geometry(model):
    points = {x for x in product(range(-4, 7, 2), repeat=3) if sum(x) % 4 == 0}
    for group, r2, axial in [(model.FIRST, 3, 1), (model.THREE, 19, 5), (model.SIX, 19, 1)]:
        expected = {
            x for x in points if sum((a - 1) ** 2 for a in x) == r2 and sum(x) - 3 == axial
        }
        assert len(expected) == len(group) and expected == set(group)


def verify(model, grid):
    def shell(points):
        # Invert the primitive translation matrix from the Cartesian site list.
        total = np.zeros_like(grid)
        for site in points:
            shift = tuple((sum(site) - 2 * x) // 4 for x in site)
            total += np.roll(grid, tuple(-i for i in shift), axis=(0, 1, 2))
        return total

    a, b, c = map(shell, (model.FIRST, model.THREE, model.SIX))
    m = grid + a
    g = a + b + c
    u = 1 + 4 * a * a - b * b + 2 * a * c
    qm = sum(np.roll(m, -2, axis) for axis in range(3))
    lap = sum(np.roll(a, 1, axis) for axis in range(3)) - grid
    assert u.sum() == (lap**2).sum()
    assert (qm**2).sum() == (g**2).sum()
    assert 15 * (m**2).sum() <= 16 * (g**2).sum() + 24 * u.sum()
    wrong = np.count_nonzero(m)
    flag = (abs(a) != 1) | (abs(c) != 2) | (g != 0)
    assert wrong <= 64 * np.count_nonzero(flag)
    assert bool(wrong) == bool(np.any(flag))
    assert 3 * wrong <= 2 * m.size + (g * g).sum() / 4 + 3 * np.count_nonzero(abs(a) == 3)
    if np.all(abs(a) == 1) and not np.any(g):
        assert 3 * wrong <= 2 * m.size
        assert wrong <= np.count_nonzero(c == 0) - 3 * np.count_nonzero(abs(c) == 4)
    if not wrong:
        assert np.array_equal(c, -2 * np.roll(grid, (-1, -1, -1), axis=(0, 1, 2)))
    return Q(wrong, m.size)


def test_periodic_count_identities(model):
    rng = np.random.default_rng(411)
    for shape in [(2, 3, 4), (5, 7, 8), (6, 6, 6)]:
        for _ in range(15):
            verify(model, rng.choice((-1, 1), size=shape))
    # A perfect stack with a free layer sequence.
    i, j, k = np.indices((6, 6, 6))
    stack = np.array([1, -1, -1, -1, 1, 1])[(i + k) % 6] * (-1) ** (j + k)
    assert verify(model, stack) == 0
    examples = [np.array(seq)[(i - j) % len(seq)] for seq in (model.PERFECT, model.HIDDEN)]
    assert [verify(model, 2 * h - 1) for h in examples] == [0, Q(2, 3)]
    ordered, t0 = model.layers(model.PERFECT)
    hidden, t1 = model.layers(model.HIDDEN)
    assert model.merged(ordered) == model.merged(hidden) == {(1, 5): Q(1, 2), (2, 4): Q(1, 2)}
    assert t0 == 0 and t1 == Q(2, 3)
    assert sum(p for counts, p in hidden.items() if counts[2] % 2) == t1
    # Uniformly changing the omitted vertex breaks the degeneracy.
    h = examples[1]
    four = np.stack([h] + [np.roll(h, -1, axis) for axis in range(3)])
    retained = four.sum(axis=0) - four
    extreme = (retained == 0) | (retained == 3)
    assert not extreme[0].any()
    assert Q(np.count_nonzero(extreme), extreme.size) == Q(1, 6)


def test_all_count_scores(model):
    for counts in product(range(4), range(4), range(7)):
        a, b, c = model.signs(counts)
        assert any(model.flags(counts)) == (abs(a) != 1 or abs(c) != 2 or a + b + c != 0)
        score = model.score(counts)
        assert Q(-16, 3) <= score <= 64 * any(model.flags(counts))
        assert score <= model.separate_bound(*model.flags(counts))
    with pytest.raises(ValueError):
        model.score((1, 2, 7))
    with pytest.raises(ValueError):
        model.score((1, 2, 4), Q(1, 2))


def test_site_noise(model):
    e = Q(1, 100)
    for k in model.COUNTS:
        outputs = [model.flip_law(n, j, e) for n, j in zip((3, 3, 6), k, strict=True)]
        expected = Q(0)
        hit = Q(0)
        for obs in model.COUNTS:
            weight = prod(law[v] for law, v in zip(outputs, obs, strict=True))
            expected += weight * model.score(obs, e)
            hit += weight * any(model.flags(obs))
        assert expected == model.score(k)
        assert hit == model.noisy_flag(k, e)
    for factor, count in [(64, 19172), (1, 299)]:
        assert model.zero_flag_cost(factor) == count
        p = 1 - 0.01 / factor
        assert p**count < 0.05 < p ** (count - 1)


def test_isolated_outer_harmonic(model):
    delay, margin = model.harmonic()
    hidden, _ = model.layers(model.HIDDEN)
    ordered, _ = model.layers(model.PERFECT)
    bounds = {}
    for b, c in product(range(4), range(7)):
        phases = [
            np.cos(np.pi * delay * (12.78 * sum(x) + 13.72 * sum(y)))
            for x in product((-1, 1), repeat=b)
            for y in product((-1, 1), repeat=c)
        ]
        assert min((-1) ** c * z for z in phases) >= margin - 1e-12
        bounds[b, c] = min(phases), max(phases)
    low = sum(float(p) * bounds[b, c][0] for (_, b, c), p in ordered.items())
    high = sum(float(p) * bounds[b, c][1] for (_, b, c), p in hidden.items())
    assert low > 0.966 and high < -0.31
    assert model.gaussian_response(delay, 0.5) < 0.003


def test_false_signs_and_origin_tolerance(model):
    delay, _ = model.harmonic()
    # Directly sample triplets about every projection sum, including asymmetric offsets.
    b, c = np.meshgrid(np.arange(-3, 4), np.arange(-6, 7))
    lines = (12.78 * b + 13.72 * c) / 2
    original = np.cos(2 * np.pi * delay * lines)
    triplet = np.mean(
        [np.cos(2 * np.pi * delay * (lines + s)) for s in (-2.158, 0, 2.158)], axis=0
    )
    np.testing.assert_allclose(triplet, model.nitrogen_response(delay) * original, atol=1e-12)
    assert (triplet * original < 0).all()
    shifted = np.cos(2 * np.pi * delay * (lines + 0.5 / delay))
    np.testing.assert_allclose(shifted, -original, atol=1e-12)

    # Independent per-site errors can align with each projection at both extremes.
    assert model.phase_bound(delay, 0.00944) < 1 / 3 < model.phase_bound(delay, 0.00945)
    for eb, ec, origin in product((-0.01, 0.01), (-0.03, 0.03), (-0.00944, 0.00944)):
        perturbed = lines + (3 * eb + 6 * ec) / 2 + origin
        signed = (-1.0) ** c * np.cos(2 * np.pi * delay * perturbed)
        assert signed.min() > 0.5
