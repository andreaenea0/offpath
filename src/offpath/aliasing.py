"""What is forced by a periodized finite-displacement calculation?

The equivalence class fixes *matrices* at wavevectors commensurate with the
source cell. It does not impose a real-space cutoff or long-range electrostatics.
"""

from collections import deque
from math import gcd

import numpy as np

from .model import signed_frequency
from .search import _check


def source_matrix(ph):
    """Integer row lattice of the actual supercell in the primitive basis."""
    raw = ph.supercell.cell @ np.linalg.inv(ph.primitive.cell)
    s = np.rint(raw).astype(np.int64)
    if not np.allclose(raw, s, atol=1e-7, rtol=0) or (
        len(ph.primitive) * abs(round(np.linalg.det(s))) != len(ph.supercell)
    ):
        raise ValueError("the supercell is inconsistent with the primitive lattice")
    return s


def _group(generators, n):
    """Enumerate a finite subgroup and lifts by a walk using positive generators."""
    origin = (0, 0, 0)
    lifts = {origin: origin}
    queue = deque([origin])
    while queue:
        v = queue.popleft()
        for i, g in enumerate(generators):
            w = tuple((a + b) % n for a, b in zip(v, g))
            if w not in lifts:
                t = list(lifts[v])
                t[i] += 1
                lifts[w] = tuple(t)
                queue.append(w)
    if len(lifts) != n:
        raise ArithmeticError("failed to enumerate the finite lattice quotient")
    return lifts


class SourceGrid:
    """Exact reduced q points and cell representatives for an integer row lattice.

    Construction uses the adjugate modulo the absolute determinant. Enumeration
    is linear in the number of primitive cells, even for skew supercells.
    """

    def __init__(self, matrix):
        raw = np.asarray(matrix)
        if raw.shape != (3, 3) or raw.dtype.kind not in "iu":
            raise ValueError("expected a 3 × 3 integer matrix")
        a, b, c = raw.tolist()

        def cross(x, y):
            return [
                x[1] * y[2] - x[2] * y[1],
                x[2] * y[0] - x[0] * y[2],
                x[0] * y[1] - x[1] * y[0],
            ]

        cols = [cross(b, c), cross(c, a), cross(a, b)]
        n = abs(sum(x * y for x, y in zip(a, cols[0])))
        if not n:
            raise ValueError("singular source matrix")
        self.index = n
        self.matrix = raw.copy()
        self.numerators = np.asarray(sorted(_group(cols, n)), dtype=np.int64)
        self.representatives = np.asarray(
            list(_group(list(zip(*cols)), n).values()), dtype=np.int64
        )

    @property
    def points(self):
        return self.numerators / self.index

    def parity(self):
        """Count self-inverse q points and the other q,-q pairs exactly.

        For real force constants every odd imaginary same-site signal
        vanishes at a self-inverse q. A nonzero pair count is necessary
        but not sufficient for a particular signal to be observable.
        """
        fixed = sum(all((2 * v) % self.index == 0 for v in q) for q in self.numerators.tolist())
        return {
            "self_inverse_points": fixed,
            "opposite_pairs": (self.index - fixed) // 2,
            "odd_channel_blind": fixed == self.index,
        }

    def contains(self, m, n):
        """Check S m = 0 modulo n using integer arithmetic, even near a boundary."""
        if (
            type(n) is not int
            or n < 1
            or np.shape(m) != (3,)
            or np.asarray(m).dtype.kind not in "iu"
        ):
            raise ValueError("expected an integer triple and positive denominator")
        return all(
            sum(a * int(b) for a, b in zip(row, m)) % n == 0 for row in self.matrix.tolist()
        )

    def extension(self, model, q):
        """One finite continuation, a convex combination of the pinned matrices.

        This deliberately diagnostic construction is not a force-constant fit.
        The choice of representatives matters between source nodes.
        """
        raw = np.asarray(q, dtype=float)
        if model.ndim != 3 or raw.shape != (3,) or not np.isfinite(raw).all():
            raise ValueError("expected a 3D model and one finite wavevector")
        result = np.zeros((model.size, model.size), dtype=complex)
        batch = max(1, min(128, 2**18 // (self.index + model.size**2 + len(model.r))))
        for i in range(0, self.index, batch):
            nodes = self.numerators[i : i + batch] / self.index
            angles = 2j * np.pi * ((raw - nodes) @ self.representatives.T)
            weights = abs(np.exp(angles).mean(axis=1)) ** 2
            result += np.einsum("i,ijk->jk", weights, model.matrices(nodes))
        return result

    def report(self, model, tol, *, witness=None, prove=False):
        """Inspect the full set of pinned wavevectors at the given threshold.

        With proof, a forced hit or a clear extension is certified using Arb.
        A witness is (integer numerator, positive denominator), in primitive rlu.
        """
        _check(tol)
        if model.ndim != 3:
            raise ValueError("a 3D crystal model is required")
        values = model.lowest(self.points)
        j = int(np.argmin(values))
        row = self.numerators[j].tolist()
        common = gcd(self.index, *row)
        info = {
            "matrix": self.matrix.tolist(),
            "index": self.index,
            "parity": self.parity(),
            "threshold_thz": float(tol),
            "grid_min_thz": float(signed_frequency(values[j])),
            "grid_numerator": [x // common for x in row],
            "grid_denominator": self.index // common,
            "grid_status": "numerical_hit" if values[j] < -(tol**2) else "no_sample_hit",
        }
        if prove:
            from .proof import verify_source

            info["grid_status"] = verify_source(model, self, tol)
        if witness is not None:
            m, n = witness
            shared = self.contains(m, n)
            q = np.asarray(m) / n
            alternative = np.linalg.eigvalsh(self.extension(model, q))[0]
            info["point"] = {
                "numerator": list(map(int, m)),
                "denominator": n,
                "pinned": shared,
                "model_thz": float(signed_frequency(model.lowest(q))),
                "extension_thz": float(signed_frequency(alternative)),
            }
            if prove:
                from .proof import verify_witness

                hit = verify_witness(model, m, tol, denominator=n)
                info["point"]["verified_hit"] = hit
                info["point"]["opposite_global_verdict_proved"] = (
                    hit and not shared and info["grid_status"] == "clear_extension"
                )
        return info


class PathLift:
    """A positive scalar Fourier perturbation invisible on specified planes.

    Each integer normal a defines the planes a.q ∈ Z. The product vanishes
    there and has unit gain at the given rational point. No fitted force
    constants are changed in place. See docs/aliasing.md for assumptions.
    """

    def __init__(self, normals, numerator, denominator):
        a = np.asarray(normals)
        if (
            a.ndim != 2
            or len(a) == 0
            or a.shape[1] != 3
            or a.dtype.kind not in "iu"
            or np.shape(numerator) != (3,)
            or np.asarray(numerator).dtype.kind not in "iu"
            or type(denominator) is not int
            or denominator < 2
        ):
            raise ValueError("use integer normals and a rational wavevector")
        self.normals = a.copy()
        self.orders = tuple(
            denominator
            // gcd(denominator, sum(int(x) * int(y) for x, y in zip(row, numerator)))
            for row in a
        )
        if 1 in self.orders:
            raise ValueError("the point lies on a protected plane")

    def gain(self, q):
        """Floating-point display value of the dimensionless response."""
        q = np.asarray(q, dtype=float)
        if q.ndim < 1 or q.shape[-1] != 3 or not np.isfinite(q).all():
            raise ValueError("expected finite 3D wavevectors")
        result = np.ones(q.shape[:-1])
        for a, d in zip(self.normals, self.orders):
            x = q @ a
            x = x - np.rint(x)
            result *= 1 - (np.sinc(d * x) / np.sinc(x)) ** 2
        return np.clip(result, 0, 1)

    def fixes(self, grid):
        """Exact modular test on the source-cell quotient."""
        return all(
            any(
                sum(x * y for x, y in zip(row, m)) % grid.index == 0
                for row in self.normals.tolist()
            )
            for m in grid.numerators.tolist()
        )

    def path_bound(self, path):
        """Exact rational upper bound on gain along all binary64 segments.

        For each normal, bound distance to a shared integer at the endpoints.
        The linear segment stays between them. Use 1-cos x ≤ x²/2 and π² < 10.
        """
        from fractions import Fraction

        def segment(u, v):
            result = Fraction(1)
            for a, d in zip(self.normals.tolist(), self.orders):
                x, y = [
                    sum(i * Fraction.from_float(float(t)) for i, t in zip(a, p)) for p in (u, v)
                ]
                k = round((x + y) / 2)
                e = max(abs(x - k), abs(y - k))
                result = min(result, Fraction(10 * (d * d - 1), 3) * e**2)
            return result

        bounds = []
        for (_, u), (_, v) in path:
            if np.shape([u, v]) != (2, 3):
                raise ValueError("expected 3D segments")
            bounds.append(segment(u, v))
        return max(bounds)
