"""Use space-group images of measured matrices in a periodic-gauge fit."""

from dataclasses import dataclass

import numpy as np

from .sampling import SamplingPlan


@dataclass(frozen=True)
class _Action:
    rotation: np.ndarray
    cartesian: np.ndarray
    permutation: np.ndarray
    shifts: np.ndarray

    def images(self, points, matrices):
        # If R' = W R + t_j - t_i, the output block gets the phase
        # exp[2 pi i q'.(t_j-t_i)]. A pure permutation loses this phase.
        n = len(self.permutation)
        phase = np.repeat(np.exp(2j * np.pi * (points @ self.shifts.T)), 3, axis=1)
        u = np.kron(np.eye(n)[np.argsort(self.permutation)], self.cartesian)
        return u @ (phase.conj()[:, :, None] * matrices * phase[:, None, :]) @ u.T


def _action(crystal, rotation, translation, support, tol):
    w = np.asarray(rotation)
    v = np.asarray(translation, dtype=float)
    if (
        w.shape != (3, 3)
        or w.dtype.kind not in "iu"
        or np.any(np.abs(w.astype(float)) > 1000)
        or abs(round(np.linalg.det(w))) != 1
        or v.shape != (3,)
        or not np.isfinite(v).all()
        or np.any(abs(v) > 1e6)
    ):
        raise ValueError("use a unimodular integer rotation and a finite fractional shift")
    w = w.astype(np.int64)
    cell = np.asarray(crystal.cell)
    cart = cell.T @ w @ np.linalg.inv(cell.T)
    if not np.allclose(cart.T @ cart, np.eye(3), rtol=0, atol=tol):
        raise ValueError("rotation does not preserve the lattice metric")
    p = np.asarray(crystal.positions)
    delta = (p @ w.T + v)[:, None, :] - p[None, :, :]
    shifts = np.rint(delta).astype(np.int64)
    ok = np.max(abs(delta - shifts), axis=2) <= tol
    if not (np.all(ok.sum(axis=0) == 1) and np.all(ok.sum(axis=1) == 1)):
        raise ValueError("operation does not permute the sites uniquely")
    perm = ok.argmax(axis=1)
    for values in (crystal.symbols, crystal.masses):
        if not np.array_equal(np.asarray(values)[perm], values):
            raise ValueError("operation changes species or masses")
    shifts = shifts[np.arange(len(p)), perm]
    for (i, j), rows in support.items():
        images = np.array(rows, dtype=int).reshape(-1, 3) @ w.T + shifts[j] - shifts[i]
        if set(map(tuple, images)) != set(support[perm[i], perm[j]]):
            raise ValueError("the cutoff support is not closed under the operation")
    return _Action(w, cart, perm, shifts)


class StarPlan:
    """Recover real force constants using extra observations implied by symmetry.

    Supply integer fractional rotations W and fractional shifts v in the
    column convention x' = W x + v (as in spglib). Identity is implicit.
    Each supplied operation acts once on each probe, with no group generation
    or deduplication. Repeated images count as repeated least-squares rows.
    The input matrices must obey the operations in the periodic gauge.
    Geometry checks alone cannot guarantee that physical assumption.

    report() is a sufficient rank test on the enlarged observations. Failure
    does not rule out identification with further constraints. Gram bounds
    use the expanded rows, which are correlated copies of measured data.
    """

    def __init__(self, crystal, radius, probes, operations, *, tol=1e-7):
        if not 0 < tol < 0.5:
            raise ValueError("use a positive matching tolerance below 0.5")
        base = SamplingPlan(crystal, radius, probes)
        self.probes = base.probes
        self.points = base.points
        self.actions = tuple(_action(crystal, w, v, base.support, tol) for w, v in operations)
        expanded = list(base.probes)
        for action in self.actions:
            inverse = np.rint(np.linalg.inv(action.rotation)).astype(np.int64)
            for a, b, c, d in self.probes:
                expanded.append((*([a, b, c] @ inverse), d))
        self.expanded = SamplingPlan(crystal, radius, expanded)

    def report(self, *, bounds=None):
        return self.expanded.report(bounds=bounds)

    def expand(self, matrices):
        """Return the input matrices followed by their images in operation order."""
        y = np.asarray(matrices, dtype=complex)
        n = len(self.probes)
        size = 3 * len(self.expanded.crystal.masses)
        if y.shape != (n, size, size) or not np.isfinite(y).all():
            raise ValueError("expected one finite (3N,3N) matrix per input probe")
        out = [y]
        points = self.expanded.points
        for k, action in enumerate(self.actions, 1):
            out.append(action.images(points[k * n : (k + 1) * n], y))
        return np.concatenate(out)

    def fit(self, matrices):
        """Return the fitted model and the maximum residual over all images."""
        return self.expanded.fit(self.expand(matrices))
