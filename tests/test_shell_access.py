"""Independent spatial averaging, exact count transforms and null-vector checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from random import Random

import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import shell_access

    return shell_access


def diamond_box(box):
    basis = [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]
    return {
        tuple(4 * i + a + t for i, a in zip(cell, site, strict=True))
        for cell, site, t in product(product(box, repeat=3), basis, (0, 1))
    }


def test_symmetrized_periodic_cells(model):
    sites = sorted(diamond_box(range(2)))
    rng = Random(917)
    tetra = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    for count in (0, 11, 32, 49, 64):
        heavy = set(rng.sample(sites, count))
        abc, ad = [], []
        wrong = 0
        for origin in sites:
            polarity = (-1) ** origin[0]
            direct = [
                tuple((a + polarity * b) % 8 for a, b in zip(origin, v, strict=True))
                for v in tetra
            ]
            wrong += sum(x in heavy for x in direct) != 2
            # Use only the proper rotation subgroup for the positive result.
            for perm in permutations(range(3)):
                parity = (-1) ** sum(i > j for i, j in combinations(perm, 2))
                for signs in product((-1, 1), repeat=3):
                    if prod(signs) != polarity or parity != polarity:
                        continue

                    def image(x, origin=origin, signs=signs, perm=perm):
                        return tuple((origin[j] + signs[j] * x[perm[j]]) % 8 for j in range(3))

                    a, b, c, d = [
                        sum(image(x) in heavy for x in group) for group in model.GROUPS
                    ]
                    abc.append((a, b, c))
                    ad.append((a, d))
        rng.shuffle(ad)
        assert model.estimate(abc, ad) == Q(wrong, len(sites))


def test_count_scores_noise_and_variance(model):
    for flip in (Q(0), Q(1, 10)):
        eta = 1 - 2 * flip
        scores = []
        for a, b, c, d in product(range(4), range(4), range(4), range(3)):
            counts = a, b, c, d
            expected = sum(
                coefficient
                * prod(
                    model.symmetric(len(group), count, k)
                    for group, count, k in zip(model.GROUPS, counts, orders, strict=True)
                )
                for orders, coefficient in model.TERMS.items()
            )
            assert model.abc_score(a, b, c) + model.ad_score(a, d) == expected
        for bits in product((0, 1), repeat=11):
            a, b, c, d = sum(bits[:3]), sum(bits[3:6]), sum(bits[6:9]), sum(bits[9:])
            scores.append(model.estimate([(a, b, c)], [(a, d)], flip))
        average = sum(scores) / len(scores)
        assert average == Q(5, 8)
        variance = sum((x - average) ** 2 for x in scores) / len(scores)
        assert variance == (12 / eta**4 + 159 / eta**8) / 64

    for n in (2, 3):
        for degree in range(n + 1):
            for true in product((-1, 1), repeat=n):
                expected = Q(0)
                for flips in product((-1, 1), repeat=n):
                    count = sum(x == f for x, f in zip(true, flips, strict=True))
                    errors = flips.count(-1)
                    expected += (
                        flip**errors
                        * (1 - flip) ** (n - errors)
                        * model.symmetric(n, count, degree)
                    )
                assert expected == eta**degree * sum(
                    prod(v) for v in combinations(true, degree)
                )
    with pytest.raises(ValueError):
        model.estimate([(0, 0, 0)], [(1, 0)], Q(1, 2))
    with pytest.raises(ValueError):
        model.estimate([], [(1, 0)])
    with pytest.raises(ValueError):
        model.estimate([(0, 1, 4)], [(1, 0)])


def test_all_quartets_and_integer_obstruction(model):
    matrix = model.incidence()
    dimensions, witness = model.obstruction(matrix)
    assert dimensions == (271, 628, 205)
    assert model.verify(matrix, witness)
    assert not model.verify(matrix, {**witness, model.TETRA: witness[model.TETRA] + 1})
    assert model.score_expansion() == {model.TETRA: 3}

    # Independent conventional-cell patch and distances. Check the target by
    # looking for a physical centre instead of inferring it from a shape code.
    sites = diamond_box(range(-2, 3))
    patch = {p for p in sites if sum((a - 1) ** 2 for a in p) <= 19} - {(0, 0, 0), (1, 1, 1)}
    assert len({tuple(sorted(x)) for x in patch}) == 12
    tetra = {
        frozenset(q for q in patch if sum((a - b) ** 2 for a, b in zip(q, p, strict=True)) == 3)
        for p in sites
    }
    signatures = Counter()
    seen = 0
    for parity in [0, 1]:
        group = [p for p in patch if p[0] % 2 == parity]
        for q in combinations(group, 4):
            code = model.shape(q)
            assert (code == model.TETRA) == (frozenset(q) in tetra)
            seen += code == model.TETRA
            signatures[tuple(sorted(tuple(sorted(x)) for x in q))] += witness.get(code, 0)
    assert seen == 9
    assert len(signatures) == 271
    assert not any(signatures.values())


def test_geometry_without_base_encoding(model):
    """Check all classes by signed frames on a conventional cell, no packed coordinates."""
    import numpy as np

    sites = diamond_box(range(-2, 3))
    patch = {p for p in sites if sum((a - 1) ** 2 for a in p) <= 19} - {(0, 0, 0), (1, 1, 1)}
    frames = np.array(
        [
            np.eye(3, dtype=int)[list(perm)] * np.array(signs)
            for perm in permutations(range(3))
            for signs in product((-1, 1), repeat=3)
            if prod(signs) == 1
        ]
    )
    signatures = set()
    observed = {}
    for parity in [0, 1]:
        qs = list(combinations(sorted(x for x in patch if x[0] % 2 == parity), 4))
        vectors = np.array(qs)
        if parity:
            vectors = 1 - vectors
        images = vectors @ frames[:, None]
        order = np.lexsort(images[..., ::-1].transpose(3, 0, 1, 2))
        ordered = np.take_along_axis(images, order[..., None], axis=2)
        offsets = (ordered[:, :, 1:] - ordered[:, :, :1]).astype("int8")
        for q, batch in zip(qs, offsets.swapaxes(0, 1), strict=True):
            # Byte ordering chooses a different representative from the proof.
            key = min(u.tobytes() for u in batch)
            signatures.add(key)
            assert observed.setdefault(model.shape(q), key) == key
    assert len(signatures) == len(observed) == 628


def test_nonuniform_quartet_perturbation():
    for p in (Q(1, 8), Q(1, 2), Q(7, 10)):
        for sign in (-1, 1):
            law = {}
            for bits in product((0, 1), repeat=4):
                base = prod(p if v else 1 - p for v in bits)
                g = prod((v - p) / max(p, 1 - p) for v in bits)
                law[bits] = base * (1 + sign * g)
            assert min(law.values()) >= 0 and sum(law.values()) == 1
            for omit in range(4):
                marginal = Counter()
                for bits, mass in law.items():
                    marginal[bits[:omit] + bits[omit + 1 :]] += mass
                for triple, mass in marginal.items():
                    assert mass == prod(p if v else 1 - p for v in triple)
            moment = sum(prob * prod(2 * v - 1 for v in t) for t, prob in law.items())
            assert moment == (2 * p - 1) ** 4 + sign * (2 * min(p, 1 - p)) ** 4


def test_single_site_is_redundant_but_pair_is_not(model):
    # For every class, each possible image of one label has equal multiplicity.
    for site in model.patch(19):
        members = Counter(permutations(site))
        assert len(set(members.values())) == 1

    # In the six-site class a uniform random orientation still distinguishes
    # a heavy pair with a common +2 coordinate from one without.
    def overlap(pair):
        counts = Counter()
        for perm in permutations(range(3)):
            transformed = {tuple(p[i] for i in perm) for p in pair}
            counts[len(transformed.intersection(model.D))] += 1
        return counts

    assert overlap(model.D) == {0: 4, 2: 2}
    assert overlap(((-2, 0, 2), (0, 2, -2))) == {0: 2, 1: 4}
