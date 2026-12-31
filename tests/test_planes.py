from itertools import product
from pathlib import Path

import numpy as np
import pytest

from offpath import Crystal, from_phonopy, load_phonopy
from offpath.planes import PlanePlan, _anchors, plane_nullity


def test_cycle_count_and_rejection():
    rows = list(product(range(2), range(2), range(2)))
    assert plane_nullity(rows) == 2
    assert _anchors(rows) == ((0, 0, 0), (0, 0, 1))
    with pytest.raises(ValueError, match="adjacent layers"):
        _anchors(list(product(range(2), range(2), range(3))))
    with pytest.raises(ValueError, match="cycles"):
        _anchors([(0, 0, 0), (2, 0, 0), (0, 1, 0), (2, 1, 0)])


def test_two_layer_inverse_and_noise():
    s = Crystal(np.eye(3), np.array([[0, 0, 0], [0.5, 0.5, 0.5]]), np.ones(2), ("A", "B"))
    plan = PlanePlan(s, 0.9)
    rng = np.random.default_rng(42)
    block = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    y = np.eye(6, dtype=complex)
    y[:3, 3:] = block
    y[3:, :3] = block.conj().T
    m, miss = plan.fit(y)
    assert miss == pytest.approx(np.sqrt(6))
    np.testing.assert_allclose(m.matrices(plan.point), y - np.eye(6))
    assert np.linalg.norm(y - np.eye(6)) == pytest.approx(2 * np.linalg.norm(m.c))
    for k in (0, 1):
        q = rng.random((80, 3))
        q[:, k] = 0
        assert abs(m.matrices(q)).max() < 1e-14
    with pytest.raises(ValueError, match="Hermitian"):
        plan.fit(1j * y)


def test_empty_kernel():
    s = Crystal(np.eye(3), np.zeros((1, 3)), np.ones(1), ("A",))
    m, miss = PlanePlan(s, 0.5).fit(np.eye(3))
    assert np.linalg.norm(m.c) == 0
    assert miss == pytest.approx(np.sqrt(3))


def test_full_support_projection_is_an_isometry_and_idempotent():
    pytest.importorskip("phonopy")
    ph = load_phonopy(Path(__file__).resolve().parents[1] / "data/examples/2951.yaml.xz")
    plan = PlanePlan(from_phonopy(ph).crystal, "8.193")
    assert sum(map(len, plan.anchors.values())) == 404
    rng = np.random.default_rng(750)
    b = rng.normal(size=(60, 60)) + 1j * rng.normal(size=(60, 60))
    y = b + b.conj().T
    m, miss = plan.fit(y)
    assert np.linalg.norm(y) ** 2 == pytest.approx(miss**2 + 4 * np.linalg.norm(m.c) ** 2)
    again, err = plan.fit(m.matrices(plan.point))
    assert err < 1e-12
    np.testing.assert_allclose(again.c, m.c, atol=1e-14)


def test_exact_plane_rank_has_separate_even_and_odd_channels():
    pytest.importorskip("flint")
    from offpath.sampling import SamplingPlan

    # A 3 x 3 square of images, one layer. Four cycles split into two
    # even and two odd functions, carrying six and three amplitudes each.
    s = Crystal(np.diag([1.0, 1.0, 4.0]), np.zeros((1, 3)), np.ones(1), ("X",))
    p = SamplingPlan(s, 1.42, [(1, 1, 0, 2)])
    assert p.after_planes() == {
        "planes": {"dimension": 18, "additional_points_at_least": 2},
        "planes_and_probes": {"dimension": 12, "additional_points_at_least": 2},
    }
    # Repeating this point adds no constraint.
    assert SamplingPlan(s, 1.42, p.probes * 2).after_planes() == p.after_planes()


def test_exact_rank_for_a_reciprocal_pair():
    pytest.importorskip("flint")
    from offpath.sampling import SamplingPlan

    s = Crystal(np.eye(3), np.array([[0, 0, 0], [0.5, 0.5, 0.5]]), np.ones(2), ("A", "B"))
    p = SamplingPlan(s, 0.9, [(2, 2, 1, 4)])
    assert p.after_planes() == {
        "planes": {"dimension": 18, "additional_points_at_least": 1},
        "planes_and_probes": {"dimension": 0, "additional_points_at_least": 0},
    }
