"""Exact site, sign, symmetry and interface checks for the parity construction."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
from random import Random

import pytest


@pytest.fixture
def tp(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import tetra_parity

    return tetra_parity


CELL = {(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)}
DIAMOND = CELL | {tuple(x + 1 for x in r) for r in CELL}


def mark_counts(tp, sites, parity):
    keys = sorted({(j, x) for r in sites for j, x in enumerate(r)})
    return Counter(
        tp.mark(sites, parity, dict(zip(keys, bits, strict=True)))
        for bits in product(range(2), repeat=len(keys))
    )


def test_tetra_parity_and_marginals(tp):
    for center in DIAMOND:
        neighbours = []
        for d in product((-1, 1), repeat=3):
            point = tuple(a + b for a, b in zip(center, d, strict=True))
            if tuple(x % 4 for x in point) in DIAMOND:
                neighbours.append(point)
        assert len(neighbours) == 4
        assert sum(map(tp.flipped, neighbours)) == 1
        for parity in (-1, 1):
            counts = mark_counts(tp, neighbours, parity)
            assert counts == {s: 8 for s in product((-1, 1), repeat=4) if prod(s) == parity}

    for sites in combinations([*sorted(DIAMOND), (400, 0, 0), (400, 22, -2)], 3):
        for parity in (-1, 1):
            counts = mark_counts(tp, sites, parity)
            assert len(counts) == 8 and len(set(counts.values())) == 1


def test_all_cubic_representatives_absorb_flips(tp):
    valid = 0
    for axes, signs, offset in product(
        permutations(range(3)), product((-1, 1), repeat=3), product(range(4), repeat=3)
    ):
        image = {
            r: tuple((offset[j] + signs[j] * r[axes[j]]) % 4 for j in range(3)) for r in DIAMOND
        }
        if set(image.values()) != DIAMOND:
            continue
        valid += 1
        for sub in (CELL, DIAMOND - CELL):
            flips = {r for r in sub if tp.flipped(r) != tp.flipped(image[r])}
            if flips:
                assert any(
                    flips == {r for r in sub if r[axis] == value}
                    for axis, value in product(range(3), range(4))
                )
    assert valid == 48 * 4


def test_doubling_cancels_every_internal_vertex(tp):
    for scale in [1, 2, 4, 8]:
        counts = Counter(
            tuple(scale * (x + y) for x, y in zip(a, b, strict=True))
            for a, b in product(tp.TETRA, repeat=2)
        )
        assert {r for r, count in counts.items() if count % 2} == {
            tuple(2 * scale * x for x in v) for v in tp.TETRA
        }


def test_full_shell_and_nine_site_marginal(tp):
    near = tuple(sorted(CELL - {(0, 0, 0)}))
    outer = tuple(v for v in tp.THIRD if sum(v) == 0)
    assert len(outer) == 6
    assert mark_counts(tp, near + outer, 1) == mark_counts(tp, near + outer, -1)
    for level in [4, 8]:
        orbit = tuple(v for v in tp.THIRD if sum(v) == level)
        assert len(orbit) == 3
        sites = near + outer + orbit
        assert mark_counts(tp, sites, 1) == mark_counts(tp, sites, -1)
    for parity in (-1, 1):
        counts = mark_counts(tp, tp.THIRD, parity)
        mean = sum(n * tp.shell_statistic(s.count(1)) for s, n in counts.items())
        assert mean == 3 * parity * counts.total()
    iid_scores = [tp.shell_statistic(k) for k in range(13)]
    assert sum(comb(12, k) * s for k, s in enumerate(iid_scores)) == 0
    assert sum(comb(12, k) * s**2 for k, s in enumerate(iid_scores)) == 495 * 2**12


def test_overlap_against_explicit_priority_locations(tp):
    for size in [7, 13]:
        plan = tp.design(Q(1, 2), size) if size == 13 else tp.design(Q(3, 5), size)
        offsets = list(product(range(-(size // 2), size // 2 + 1), repeat=3))
        cubes = {
            v: {tuple(x + d for x, d in zip(v, delta, strict=True)) for delta in offsets}
            for v in (*tp.THIRD, *tp.TETRA)
        }
        for group in [tp.TETRA, *combinations(tp.THIRD, 4)]:
            sets = [cubes[v] for v in group]
            expected = Q(len(set.intersection(*sets)), len(set.union(*sets)))
            assert tp.common(group, size) == expected
        assert sum(tp.fourth(g, plan) != 0 for g in combinations(tp.THIRD, 4)) == 3


def test_patch_and_exact_design(tp):
    tp.check()
    theta = Q(1, 4) + Q(1, 10**12)
    plan = tp.design(theta)
    assert plan.width > 10**12 and plan.violation == theta
    sites = (*tp.TETRA, *tp.THIRD, *tp.TETRA)
    sample = tp.sample(sites, plan, Random(17))
    assert set(sample) <= {-1, 1}
    assert sample[:4] == sample[-4:]
    # At theta=5/8 even a complete elementary tetrahedron has the iid law.
    # A doubled tetrahedron still has nonzero fourth moment.
    plan = tp.design(Q(5, 8))
    assert tp.fourth(tp.TETRA, plan) == 0
    assert tp.fourth([tuple(2 * x for x in v) for v in tp.TETRA], plan) > 0
    for bad in [Q(1, 4), 1]:
        with pytest.raises(ValueError):
            tp.design(bad)
    with pytest.raises(ValueError):
        tp.design(theta, 7)
    with pytest.raises(ValueError):
        tp.sample([(1, 0, 1)], plan, Random(0))
