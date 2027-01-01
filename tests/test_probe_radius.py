"""Independent geometry and marginal-law checks for the probe criterion."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path

import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import probe_radius

    return probe_radius


def test_radius_from_eight_site_cubic_cell(model):
    base = [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]
    sites = {
        tuple(4 * i + a + delta for i, a in zip(rep, site, strict=True))
        for site, rep, delta in product(base, product(range(-2, 3), repeat=3), [0, 1])
    }
    # Rebuild bonds using distance alone.
    for cutoff, size, counts in [(18, 33, (0, 0)), (19, 45, (0, 9)), (24, 69, (12, 9))]:
        patch = {p for p in sites - {model.N, model.V} if model.distance(p) <= cutoff}
        assert len(patch) == size and patch == model.patch(cutoff)
        tetra = {}
        for center in sites:
            points = {p for p in patch if model.distance(p, center) == 3}
            if len(points) == 4:
                tetra[center] = points
        assert tetra == model.intact(patch)
        assert tuple(sum(c[0] % 2 == k for c in tetra) for k in (0, 1)) == counts


def test_shared_vertex_forces_distinct_residues(model):
    for x in model.patch(24):
        possible = model.neighbours(x)
        assert len({tuple(a % 4 for a in c) for c in possible}) == 4
        for c, d in combinations(possible, 2):
            assert model.neighbours(c) & model.neighbours(d) == {x}


@pytest.mark.parametrize("sign", [-1, 1])
def test_unobserved_parity(model, sign):
    law = model.assignments(sign)
    for n in (1, 2, 3):
        for take in combinations(range(4), n):
            counts = Counter(tuple(c[i] for i in take) for c in law)
            assert counts == dict.fromkeys(product((-1, 1), repeat=n), 2 ** (3 - n))
    wrong = sum(sum(c) != 0 for c in law)
    assert wrong == 5 - 3 * sign
    with pytest.raises(ValueError):
        model.violation(sign, 4)
    model.check()
