"""Independent real-space checks on the periodic and finite layer models."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def model():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
        import layer_nmr

        yield layer_nmr


def direct(p, periodic, radius=7):
    """Populate conventional cells. Distinguish A- and B-origin displacements."""
    a = {(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)}
    basis = a | {tuple(x + 1 for x in v) for v in a}
    s = Q()
    for x, y, z in product(range(-radius, radius + 1), repeat=3):
        t = x * x + y * y + z * z
        if not 0 < t <= radius**2:
            continue
        w = Q(
            512 * (2 * (t - 3 * x * x) ** 2 - (t - 3 * y * y) ** 2 - (t - 3 * z * z) ** 2),
            2 * t**5,
        )
        for i, u in enumerate(p):
            if periodic or 0 <= i + x < len(p):
                ox, oy, oz = next(b for b in basis if b[0] == i % 4)
                if ((x + ox) % 4, (y + oy) % 4, (z + oz) % 4) in basis:
                    s += u * p[(i + x) % len(p)] * w
    return s / sum(p)


@pytest.mark.parametrize("p", [(0, 1, 1, 0), (Q(4, 5), 0, 1), (Q(1, 7), 1, 0, 0, 1)])
def test_two_sublattices_and_both_surfaces(model, p):
    k = model.kernel(7)
    for periodic in (True, False):
        v = k.profile(p) if periodic else k.film([(1, x) for x in p])
        assert abs(v.value - direct(p, periodic)) <= Q(2 * k.terms, model.SCALE)
    assert k.film([(1, x) for x in p]) == k.film([(1, x) for x in reversed(p)])


def test_one_crossing(model):
    k = model.kernel()
    (lo, hi), (left, right, neg, pos, slope) = k.crossing()
    assert (lo, hi) == (662, 663)
    assert left < -39 and right > 3 and neg < 0 < pos and slope > 10
    assert k.thick_margin() > Q("0.46")
    assert k.stripe(1).value == k.stripe(1).error == 0
    assert k.stripe(2).inside("6.33", "6.34")
    assert k.stripe(3).inside(".309", ".313")
    assert k.stripe(4).inside("-1.045", "-1.041")
    assert k.stripe(10**12).inside("-2e-11", "0")


def test_blur_and_normalization(model):
    k = model.kernel()
    low, high = k.blur_bounds()
    assert low > Q("1.22") and high < Q("6.24")
    for n in range(2, 17):
        x = k.profile(model.mixed(n, 0))
        y = k.profile(model.mixed(n))
        assert x.value - x.error > y.value + y.error
        assert (n <= 3) == (y.value > y.error)
    assert k.profile(model.mixed(5)).inside("-.84", "-.82")
    # Omitting the fixed mean invalidates the per-spin upper bound.
    assert k.profile([1, 0, 0]).value > k.profile([1, 1, 0, 0]).value
    assert k.profile([Q(3, 10)] * 5).error == 0
    for bad in ([], [0], [1, 2], [-1, 1]):
        with pytest.raises(ValueError):
            k.profile(bad)
        with pytest.raises(ValueError):
            k.film([(1, x) for x in bad])


def test_mount_is_included(model):
    k = model.kernel()
    for first in (True, False):
        assert k.film(model.specimen(12, True, first)).inside("-.086", "-.084")
        assert k.film(model.specimen(12, False, first)).inside("-.402", "-.398")


def test_extrema_and_independent_edge_weights(model):
    import layer_optima as opt

    k = model.kernel(opt.RADIUS)
    assert k.terms == 5884008
    for goal in (opt.LOWER, opt.UPPER):
        n, r = goal.width, goal.memory
        assert max(opt.certify(k, goal)) <= 20
        first = opt.Averaged(k)
        both = opt.Averaged(first)
        for filt in (first, both):
            assert max(opt.certify(filt, goal)) <= 12
        # Compare twice-filtered kernel with an explicit symmetric blur.
        f = np.repeat([1.0, -1.0], n)
        f = (2 * f + np.roll(f, 1) + np.roll(f, -1)) / 4
        expected_corr = sum(x * np.mean(f * np.roll(f, j)) for j, x in enumerate(k.coeff))
        cost = sum(a * (n - 2 * model.distance(j, n)) for j, a in enumerate(both.coeff)) / n
        assert abs(cost - expected_corr) < 1e-13 * opt.SCALE
        # Independent generation of all words, oldest bit first.
        x = np.arange(1 << (r + 1))[:, None]
        bits = (x >> np.arange(r, -1, -1)) & 1
        spin = 2 * bits - 1
        changes = np.sum(np.diff(spin[:, -n - 1 :]) != 0, axis=1)
        ref = np.repeat([-1, 1], n)
        b = next(opt.reduction(k, goal))
        folded = sum(int(np.dot(ref, np.roll(ref, j))) * v for j, v in enumerate(b))
        expected = (
            n * spin[:, -1] * (spin @ b[::-1]) - folded // 2 - n * goal.penalty * (changes != 1)
        )
        got = np.column_stack(opt.edge_costs(b, goal)).ravel()
        np.testing.assert_array_equal(got, expected)
    with pytest.raises(ArithmeticError):
        opt.potential((np.array([-1]), np.array([1])))
