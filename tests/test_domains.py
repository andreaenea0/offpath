"""Count the winner partitions and all sixteen tetrahedron outcomes directly."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod
from pathlib import Path

import pytest

TETRA = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
SIGNS = tuple(product((-1, 1), repeat=4))


@pytest.fixture
def dm(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import domains

    return domains


def window(center, size):
    radius = size // 2
    return set(product(*(range(x - radius, x + radius + 1) for x in center)))


def partitions(size):
    """Expose the highest-priority seed among the remaining windows recursively."""
    windows = [window(point, size) for point in TETRA]

    @cache
    def visit(live):
        if not live:
            return {(): Q(1)}
        seeds = set().union(*(windows[i] for i in live))
        counts = Counter(tuple(i for i in live if z in windows[i]) for z in seeds)
        law = Counter()
        for block, count in counts.items():
            left = tuple(i for i in live if i not in block)
            for rest, mass in visit(left).items():
                law[tuple(sorted((block, *rest)))] += mass * Q(count, len(seeds))
        return law

    return visit(tuple(range(4)))


@pytest.mark.parametrize("size", [3, 5, 9])
def test_exact_winner_partition(dm, size):
    law = partitions(size)
    assert sum(law.values()) == 1
    assert len(law) == 15
    h, p4, p22 = dm.tetra_probabilities(size)
    assert all(isinstance(v, Q) for v in (h, p4, p22))
    assert p4 == sum(m for blocks, m in law.items() if len(blocks) == 1)
    assert p22 == sum(m for blocks, m in law.items() if all(len(b) == 2 for b in blocks))
    for j in range(1, 4):
        assert h == sum(
            m for blocks, m in law.items() if any(0 in b and j in b for b in blocks)
        )


@pytest.mark.parametrize("size", [3, 5, 9])
def test_exact_pair_overlap(dm, size):
    origin = window((0, 0, 0), size)
    for r in [
        (0, 0, 0),
        (1, 1, 1),
        (-2, 0, 2),
        (-1, 3, 1),
        (size - 1, 0, 0),
        (0, size, 1),
        (0, 0, -20),
    ]:
        other = window(r, size)
        assert dm.overlap(r, size) == Q(len(origin & other), len(origin | other))


def mark_law(balanced, unanimous):
    """Exchangeable, sign-symmetric marks, including the three extreme local laws."""
    masses = {0: balanced, 2: 1 - balanced - unanimous, 4: unanimous}
    multiplicity = Counter(abs(sum(s)) for s in SIGNS)
    return {s: masses[abs(sum(s))] / multiplicity[abs(sum(s))] for s in SIGNS}


def stitched_law(size, marks):
    """Marginalize the independent marks of each block, with no moment formulas."""

    @cache
    def marginal(block, pattern):
        return sum(m for s, m in marks.items() if tuple(s[i] for i in block) == pattern)

    law = Counter()
    for blocks, mass in partitions(size).items():
        for s in SIGNS:
            law[s] += mass * prod(marginal(b, tuple(s[i] for i in b)) for b in blocks)
    assert sum(law.values()) == 1
    return law


@pytest.mark.parametrize("size", [3, 7])
@pytest.mark.parametrize(
    ("balanced", "unanimous"),
    [(Q(1), Q(0)), (Q(0), Q(0)), (Q(0), Q(1)), (Q(2, 5), Q(1, 7))],
)
def test_exact_violation(dm, size, balanced, unanimous):
    marks = mark_law(balanced, unanimous)
    fraction = sum(m for s, m in marks.items() if sum(s))
    rho = sum(m * s[0] * s[1] for s, m in marks.items())
    law = stitched_law(size, marks)
    observed = sum(m for s, m in law.items() if sum(s))
    assert 0 < observed < 1
    assert dm.violation(size, fraction, rho) == observed
    h, p4, _ = dm.tetra_probabilities(size)
    assert sum(m * s[0] * s[1] for s, m in law.items()) == h * rho
    assert abs(observed - fraction) <= 1 - p4


@pytest.fixture
def dp(dm):
    import domain_pairs

    return domain_pairs


@pytest.mark.parametrize("theta", [Q(1, 10**8), Q(1, 2), 1 - Q(1, 10**8)])
@pytest.mark.parametrize("b", [Q(".309"), Q(1, 3), Q(".378")])
def test_joint_seam_inverse(dm, dp, theta, b):
    p = dp.parameters(theta, b)
    h, _, _ = dm.tetra_probabilities(p.size)
    assert p.size % 2 and p.size * min(theta, 1 - theta) >= dp.SCALE
    assert 0 < p.fraction < 1 and abs(p.fraction - theta) < Q(22, p.size)
    assert dp.ALL.low < p.height < dp.ALL.high
    assert -(1 - p.fraction) / 3 + p.fraction * p.height == p.r
    assert h * p.r == p.rho == -(1 - theta) / 3 + theta * b
    assert dm.violation(p.size, p.fraction, p.r) == theta


@pytest.mark.parametrize("theta", [Q(500, 1067), Q(1, 2), Q(1000, 1927)])
def test_random_triples_and_nonrandom_quadruple(dm, dp, theta):
    p = dp.parameters(theta, (1 - theta) / (3 * theta))
    assert p.rho == p.r == 0
    # A small independent check of the seam algebra alone. At zero correlation
    # the local outcome probabilities depend on the unanimous fraction only.
    size = 17
    p4 = partitions(size)[((0, 1, 2, 3),)]
    balanced = 1 - (theta - Q(5, 8) * (1 - p4)) / p4
    marks = mark_law(balanced, balanced / 3)
    assert min(marks.values()) > 0
    law = stitched_law(size, marks)
    assert sum(m for s, m in law.items() if sum(s)) == theta
    for omit in range(4):
        marginal = Counter()
        for s, mass in law.items():
            marginal[s[:omit] + s[omit + 1 :]] += mass
        assert len(marginal) == 8 and set(marginal.values()) == {Q(1, 8)}
    assert sum(prod(s) * m for s, m in law.items()) == (5 - 8 * theta) / 3 != 0


def test_joint_triangle_enclosures(dp):
    """Solve every extreme perturbation using a separate planar linear system."""
    sums = dp.dipolar.lattice()
    nm = dp.pair_nmr
    stripes = nm.stripes(nm.lattice(nm.RADIUS), nm.RADIUS)
    assert dp.dipolar_mimic.envelope(sums)[0].inside(*dp.BOX[0])
    assert sums.bound(dp.dipolar.CANCEL).inside(*dp.BOX[1])
    assert sums.ordered()[0].inside(dp.X.x_min, dp.BOX[0][1])
    for case in (dp.ALL, dp.X):
        verify_corners(dp, sums, stripes, case)


def verify_corners(dp, sums, stripes, case):
    for (x, y), low, high in dp.corners(sums, stripes, case):
        assert low.height.value + low.height.error < case.low
        assert high.height.value - high.height.error > case.high
        left = case.use_stripe_left and x == dp.enlarged_box(case)[0][0]
        third = stripes[0] if left else sums.pure
        for vertices, heights, proof in [
            ((sums.plus, sums.minus, third), (0, 0, Q(511, 512) if left else Q(1)), low),
            (stripes, (Q(511, 512), 0, Q(1, 2)), high),
        ]:
            limits = []
            for v in vertices:
                for value, rate in zip(v, dp.domains.RATE, strict=True):
                    delta = value.error + Q(rate, dp.SCALE)
                    limits.append((value.value - delta, value.value + delta))
            for a, b, c, d, e, f in product(*limits):
                det = (a - e) * (d - f) - (b - f) * (c - e)
                u, v = x - e, y - dp.dipolar.CANCEL * x - f
                w0 = (u * (d - f) - v * (c - e)) / det
                w1 = (v * (a - e) - u * (b - f)) / det
                weights = (w0, w1, 1 - w0 - w1)
                assert min(weights) > Q(".005")
                for w, bound in zip(weights, proof.weights, strict=True):
                    assert abs(w - bound.value) <= bound.error
                height = sum(w * h for w, h in zip(weights, heights, strict=True))
                assert abs(height - proof.height.value) <= proof.height.error


def test_x_independent_laws(dp, dm):
    lower, upper = [1 / (1 + 3 * b) for b in reversed(dp.X_BAND)]
    assert (lower, upper) == (Q(1000, 2329), Q(40, 43))
    assert upper - lower > Q(1, 2)
    for theta in (lower, Q(5, 8), upper):
        p = dp.parameters(theta, (1 - theta) / (3 * theta), dp.X)
        assert p.rho == 0
        assert dp.X.low < p.height < dp.X.high
        assert dm.violation(p.size, p.fraction, p.r) == theta

    # For 5/8 violations and rho=0 all labelled tetrahedra are equiprobable,
    # even with interfaces. Check using every partition of the four winners.
    p = dp.parameters(Q(5, 8), Q(1, 5), dp.X)
    assert p.fraction == Q(5, 8)
    marks = mark_law(1 - p.fraction, (1 - p.fraction) / 3)
    assert stitched_law(7, marks) == {s: Q(1, 16) for s in SIGNS}


def test_x_common_nonzero_pair_law(dp, dm):
    rho = Q(1, 40)
    start = Q(1075, 2329)
    for theta in (start, Q(3, 4), 1 - Q(1, 10**9)):
        b = (rho + (1 - theta) / 3) / theta
        p = dp.parameters(theta, b, dp.X)
        assert p.rho == rho
        assert dm.violation(p.size, p.fraction, p.r) == theta
    assert (1 - start) / 2 == Q(627, 2329) > Q(".2692")
