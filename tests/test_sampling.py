import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from offpath import Crystal, Model
from offpath.sampling import SamplingPlan, pair_support

CRYSTAL = Crystal(np.diag([1.0, 3.0, 3.0]), np.zeros((1, 3)), np.ones(1), ("X",))
ROWS = [(0, 0, 0, 1), (1, 0, 0, 3)]


def test_radius_is_closed_and_decimal_exact():
    assert pair_support(CRYSTAL, "0.99999999999999999999")[0, 0] == ((0, 0, 0),)
    assert pair_support(CRYSTAL, "1")[0, 0] == ((-1, 0, 0), (0, 0, 0), (1, 0, 0))


def test_skew_lattice_and_pair_offsets():
    a = np.array([[1.0, 0.0, 0.0], [2.25, 0.25, 0.0], [0.2, 0.3, 1.0]])
    p = np.array([[0.9, 0.2, 0.1], [0.1, 0.9, 0.7]])
    c = Crystal(a, p, np.ones(2), ("X", "Y"))
    support = pair_support(c, "1.017")
    for (i, j), rows in support.items():
        ref = [
            r
            for r in product(range(-14, 15), range(-8, 9), range(-3, 4))
            if np.linalg.norm((np.array(r) + p[j] - p[i]) @ a) <= 1.017
        ]
        assert list(rows) == ref


def test_round_trip_hides_nothing_about_skew_blocks():
    plan = SamplingPlan(CRYSTAL, 1, ROWS)
    b = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1.0]])
    model = Model([[-1, 0, 0], [0, 0, 0], [1, 0, 0]], [b.T, np.diag([1, 2, 3]), b])
    recovered, residual = plan.fit(model.matrices(plan.points))
    np.testing.assert_allclose(recovered.c, model.c, atol=2e-15)
    assert residual < 2e-15
    with pytest.raises(ValueError, match="unresolved"):
        SamplingPlan(CRYSTAL, 1, ROWS[:1]).fit([np.eye(3)])
    # In a misspecified model, extra observations must leave a residual.
    _, miss = SamplingPlan(CRYSTAL, 0.9, ROWS).fit(model.matrices(plan.points))
    assert miss > 1


def test_exact_rank_and_strict_gram_bounds():
    pytest.importorskip("flint")
    plan = SamplingPlan(CRYSTAL, 1, ROWS)
    assert plan.report(bounds=(1, 4))["bounds_proved"]
    assert not plan.report(bounds=(1.5, 4))["bounds_proved"]
    no = SamplingPlan(CRYSTAL, 1, [(0, 0, 0, 1), (1, 0, 0, 2)])
    assert no.report()["deficient_pairs"] == [[0, 0, 1]]
    with pytest.raises(ValueError):
        plan.report(bounds=(2, 2))


@pytest.mark.parametrize("d", [1, 2, 3, 4, 6])
def test_integer_gram_matches_complex_observation(d):
    plan = SamplingPlan(CRYSTAL, 1, [(1, -2, 1, d)])
    rows = plan.support[0, 0]
    v = np.exp(2j * np.pi * plan.points @ np.array(rows).T)
    np.testing.assert_allclose(plan._gram2(rows), 2 * (v.conj().T @ v).real, atol=1e-14)


@pytest.mark.parametrize("bad", [[], [(1, 0, 0, 5)], [(0.25, 0, 0, 1)], [(1, 0, 0)]])
def test_reject_unsupported_probes(bad):
    with pytest.raises(ValueError):
        SamplingPlan(CRYSTAL, 1, bad)


def test_matrix_validation():
    plan = SamplingPlan(CRYSTAL, 1, ROWS)
    for y in [np.zeros((2, 3)), np.full((2, 3, 3), np.nan), np.ones((2, 3, 3)) * 1j]:
        with pytest.raises(ValueError):
            plan.fit(y)


def test_archived_compact_witness_preserves_the_line_data():
    root = Path(__file__).resolve().parents[1] / "data"
    for record in json.loads((root / "compact.json").read_text()):
        r, c = [], []
        b = np.array(record["axis_numerators"]) / record["axis_denominator"]
        for t, w in [
            ([1, 0, 0], 1),
            ([0, 1, 0], 1),
            ([0, 0, 1], 2),
            ([1, 0, 1], -1),
            ([0, 1, 1], -1),
        ]:
            block = np.zeros((3 * len(b), 3 * len(b)))
            for j, v in enumerate(b):
                block[3 * j : 3 * j + 3, 3 * j : 3 * j + 3] = np.cross(w * v, np.eye(3)).T
            r.extend([t, [-x for x in t]])
            c.extend([block, block.T])
        delta = Model(r, c)
        ref = root / "proofs" / str(record["mp_id"])
        path = json.loads(ref.with_suffix(".json").read_text())["path"]
        q = np.concatenate([np.linspace(u, v, 17) for (_, u), (_, v) in path])
        assert abs(delta.matrices(q)).max() < 1e-13
        star = np.ones(3) / 3
        assert abs(delta.matrices(star)).max() > 0.1
        with np.load(ref.with_suffix(".npz")) as z:
            model = Model(z["r"], z["c"])
        point = np.array(record["numerator"]) / record["index_after"]
        base = model.matrices(point)
        assert np.linalg.eigvalsh(base)[0] > -0.25
        assert np.linalg.eigvalsh(base + delta.matrices(point))[0] < -0.25
