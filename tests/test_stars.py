import numpy as np
import pytest

from offpath import Crystal, Model
from offpath.stars import StarPlan

SWAP = np.eye(3, dtype=int)[[1, 0, 2]]
G = (SWAP, [0, 0, 0.5])
S = Crystal(np.eye(3), np.array([[0, 0, 0], [0, 0, 0.5]]), np.ones(2), ("A", "A"))
Q = [(1, 0, 1, 3)]


def test_glide_phase_on_directed_pair():
    # The glide sends 0->1 in the home cell to 1->0 across the top face.
    p = StarPlan(S, 0.51, Q, [G])
    b = np.arange(9).reshape(3, 3)
    c = np.zeros((3, 6, 6))
    c[1, :3, 3:] = b
    c[1, 3:, :3] = b.T
    c[2, 3:, :3] = SWAP @ b @ SWAP
    c[0] = c[2].T
    m = Model([[0, 0, -1], [0, 0, 0], [0, 0, 1]], c, S)
    y = m.matrices(p.points)
    np.testing.assert_allclose(p.expand(y), m.matrices(p.expanded.points), atol=1e-14)
    recovered, residual = p.fit(y)
    assert residual < 1e-13
    np.testing.assert_allclose(recovered.c, c, atol=1e-13)
    # Force a violation of the assumed glide. Its residual must be observable.
    assert p.fit(y + np.diag(np.arange(6)))[1] > 0.4


def test_reciprocal_action_uses_inverse_and_permutation_for_order_three():
    s = Crystal(np.eye(3), np.eye(3) * 0.25, np.ones(3), ("A",) * 3)
    w = np.eye(3, dtype=int)[[2, 0, 1]]
    plan = StarPlan(s, 0.1, [(1, 2, -1, 6)], [(w, [0, 0, 0])])
    np.testing.assert_allclose(plan.expanded.points[1], (w @ plan.points[0]) % 1)
    y = plan.expand([np.diag(np.arange(9))])
    assert y[1].diagonal().real.tolist() == [8, 6, 7, 2, 0, 1, 5, 3, 4]


@pytest.mark.parametrize(
    "op",
    [
        (np.eye(3) * 0.5, [0] * 3),
        (2 * SWAP, [0] * 3),
        (SWAP, [0, 0, 0.1]),
        (SWAP, [0, np.nan, 0]),
        ([[1, 1, 0], [0, 1, 0], [0, 0, 1]], [0] * 3),
    ],
)
def test_bad_operation(op):
    with pytest.raises(ValueError):
        StarPlan(S, 1, Q, [op])


def test_reject_inequivalent_species_and_cut_shell():
    s = Crystal(S.cell, S.positions, S.masses, ("A", "B"))
    with pytest.raises(ValueError, match="species"):
        StarPlan(s, 1, Q, [G])
    shifted = Crystal(
        S.cell, S.positions + np.array([[0, 0, 0], [0, 0, 1e-8]]), S.masses, S.symbols
    )
    with pytest.raises(ValueError, match="closed"):
        StarPlan(shifted, 0.5, Q, [G])
    p = StarPlan(S, 1, Q, [G])
    with pytest.raises(ValueError, match="input probe"):
        p.expand([np.eye(3)])
    with pytest.raises(ValueError, match="Hermitian"):
        p.fit([np.eye(6) * 1j])
