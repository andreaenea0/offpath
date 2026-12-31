"""Identifiability and inversion from complex dynamical matrices in the periodic gauge.

Coordinates are primitive fractions, Cartesian lattice vectors are rows. The
support is an explicit hypothesis on *pair distances*, independent of the fit.
"""

from fractions import Fraction
from itertools import product
from math import isqrt, lcm

import numpy as np

from .model import Model

# Twice the cosine at each residue. This lets us form twice the real Gram
# matrix with integers even though individual sine entries can be irrational.
_COS2 = {1: (2,), 2: (2, -2), 3: (2, -1, -1), 4: (2, 0, -2, 0), 6: (2, 1, -1, -2, -1, 1)}


def _scaled(array):
    values = [float(x).as_integer_ratio() for x in array.flat]
    d = lcm(*(b for _, b in values))
    return np.array([a * (d // b) for a, b in values], dtype=object).reshape(array.shape), d


def pair_support(crystal, radius):
    """Enumerate all R with |(R + s_j - s_i) A| <= radius, without rounding ties.

    The decimal spelling of the radius is exact. The input positions and
    lattice are treated as exact binary64 numbers. Positions must be wrapped
    in the supplied gauge. No force constants or symmetry operations are used.
    """
    a = np.asarray(crystal.cell, dtype=float)
    p = np.asarray(crystal.positions, dtype=float)
    n = len(crystal.masses)
    r = Fraction(str(radius))
    if (
        a.shape != (3, 3)
        or p.shape != (n, 3)
        or n == 0
        or r <= 0
        or not np.isfinite(a).all()
        or not np.isfinite(p).all()
        or p.min() < 0
        or p.max() >= 1
    ):
        raise ValueError("use a positive radius and wrapped primitive positions")
    A, d = _scaled(a)
    s, b = _scaled(p)

    # The adjugate bounds each fractional coordinate by the corresponding
    # reciprocal column norm times radius. The site offset is strictly < 1.
    def cross(x, y):
        return [x[j] * y[k] - x[k] * y[j] for j, k in ((1, 2), (2, 0), (0, 1))]

    cols = [cross(A[j], A[k]) for j, k in ((1, 2), (2, 0), (0, 1))]
    det = abs(A[0] @ cols[0])
    if not det:
        raise ValueError("singular lattice")
    limits = [
        1 + isqrt(sum(x * x for x in col) * (r.numerator * d) ** 2) // (r.denominator * det)
        for col in cols
    ]
    translations = list(product(*(range(-u, u + 1) for u in limits)))
    cart = np.array(translations, dtype=object) @ A * b
    limit = (r.numerator * d * b) ** 2 // r.denominator**2
    result = {}
    for i in range(n):
        for j in range(i, n):
            diff = cart + (s[j] - s[i]) @ A
            keep = np.sum(diff * diff, axis=1) <= limit
            rows = tuple(v for v, ok in zip(translations, keep) if ok)
            result[i, j] = rows
            if i != j:
                result[j, i] = tuple(tuple(-x for x in v) for v in reversed(rows))
    return result


def _positive_integer(a):
    from flint import fmpz_mat

    return all(fmpz_mat(a[:k, :k].tolist()).det() > 0 for k in range(1, len(a) + 1))


class SamplingPlan:
    """A fixed sampling design. Each probe is (m1, m2, m3, denominator).

    The exact Gram implementation accepts denominators 1, 2, 3, 4 and 6.
    An observation is a full complex mass-weighted dynamical matrix in THz².
    """

    def __init__(self, crystal, radius, probes):
        raw = np.asarray(probes)
        if (
            raw.ndim != 2
            or raw.shape[1] != 4
            or not len(raw)
            or raw.dtype.kind not in "iu"
            or any(d not in _COS2 for d in raw[:, 3].tolist())
        ):
            raise ValueError("expected integer probes with denominators 1, 2, 3, 4 or 6")
        self.probes = tuple((a % d, b % d, c % d, d) for a, b, c, d in raw.tolist())
        self.crystal = crystal
        self.support = pair_support(crystal, radius)

    @property
    def points(self):
        p = np.array(self.probes)
        return p[:, :3] / p[:, 3, None]

    def _gram2(self, rows):
        r = np.array(rows)
        delta = r[:, None] - r[None]
        return sum(np.array(_COS2[d])[(delta @ [a, b, c]) % d] for a, b, c, d in self.probes)

    def report(self, *, bounds=None):
        """Check rank exactly per ordered atom pair. Requires the proof extra.

        Optional bounds=(lo,hi) tests lo I < AᵀA < hi I for every nonempty
        block, stacking real and imaginary rows with unit weight.
        """
        from flint import fmpz_mat

        if bounds is not None:
            lo, hi = (Fraction(str(x)) for x in bounds)
            if not 0 <= lo < hi:
                raise ValueError("invalid squared singular value bounds")
        seen = {}
        missing = []
        proved = True
        for pair, rows in self.support.items():
            if not rows:
                continue
            if rows not in seen:
                g = self._gram2(rows)
                seen[rows] = len(g) - fmpz_mat(g.tolist()).rank()
                if bounds is not None:
                    eye = np.eye(len(rows), dtype=object)
                    twice = g.astype(object)
                    proved &= _positive_integer(lo.denominator * twice - 2 * lo.numerator * eye)
                    proved &= _positive_integer(2 * hi.numerator * eye - hi.denominator * twice)
            if seen[rows]:
                missing.append([*pair, seen[rows]])
        result = {
            "full_rank": not missing,
            "deficient_pairs": sorted(missing),
            "ordered_blocks": sum(map(len, self.support.values())),
            "largest_support": max(map(len, self.support.values())),
        }
        if bounds is not None:
            result["bounds_proved"] = proved
        return result

    def fit(self, matrices):
        """Least squares over real coefficients. Reject rank deficiency and bad inputs.

        Returns (model, maximum entrywise training residual in THz²). A small
        residual on the training points cannot validate the support assumption.
        """
        n = len(self.crystal.masses)
        y = np.asarray(matrices, dtype=complex)
        if y.shape != (len(self.probes), 3 * n, 3 * n) or not np.isfinite(y).all():
            raise ValueError("expected one finite (3N,3N) matrix per probe")
        if not np.allclose(y, y.conj().transpose(0, 2, 1), rtol=0, atol=1e-8):
            raise ValueError("expected Hermitian matrices")
        r = sorted(set().union(*self.support.values()))
        ix = {v: i for i, v in enumerate(r)}
        c = np.zeros((len(r), 3 * n, 3 * n))
        for (i, j), rows in self.support.items():
            if i > j or not rows:
                continue
            v = np.exp(2j * np.pi * self.points @ np.array(rows).T)
            u = y[:, 3 * i : 3 * i + 3, 3 * j : 3 * j + 3].reshape(len(y), 9)
            x, _, rank, _ = np.linalg.lstsq(
                np.vstack([v.real, v.imag]), np.vstack([u.real, u.imag]), rcond=None
            )
            if rank != len(rows):
                raise ValueError(f"unresolved interactions for atom pair {(i, j)}")
            for t, block in zip(rows, x.reshape(-1, 3, 3)):
                c[ix[t], 3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = block
                if i != j:
                    c[ix[tuple(-z for z in t)], 3 * j : 3 * j + 3, 3 * i : 3 * i + 3] = block.T
        rev = [ix[tuple(-z for z in t)] for t in r]
        model = Model(r, (c + c[rev].transpose(0, 2, 1)) / 2, self.crystal)
        return model, float(np.max(abs(model.matrices(self.points) - y)))

    def after_planes(self):
        """Exact remaining real dimension when both entire planes are known.

        Condition on all full matrices at h=0 and k=0, then on these probes.
        Impose only real coefficients and transpose reciprocity. Each returned
        lower bound counts additional full matrices needed in that class.
        A point supplies at most two real scalar rows, or one per self parity.
        Requires the proof extra.
        """
        from flint import fmpz_mat

        def rank(mat):
            return fmpz_mat(mat.tolist()).rank()

        def contribution(g, rows, same):
            m = len(g) - rank(g)
            if not same:
                return 9 * m, (m + 1) // 2
            # Reversal commutes with the real Gram matrix. Even scalar
            # amplitudes carry symmetric tensors, odd ones skew tensors.
            rev = [rows.index(tuple(-x for x in t)) for t in rows]
            eye = np.eye(len(rows), dtype=int)
            even = len(g) - rank(g + eye - eye[rev])
            odd = m - even
            return 6 * even + 3 * odd, max(even, odd)

        cache = {}
        result = {
            name: {"dimension": 0, "additional_points_at_least": 0}
            for name in ("planes", "planes_and_probes")
        }
        for (i, j), rows in self.support.items():
            if i > j or not rows:
                continue
            key = (i == j, rows)
            if key not in cache:
                r = np.array(rows)
                # The two incidence Grams count equal projections.
                g = sum(
                    np.all(v[:, None] == v[None, :], axis=-1)
                    for v in (r[:, [1, 2]], r[:, [0, 2]])
                )
                cache[key] = [
                    contribution(mat, rows, i == j) for mat in (g, g + self._gram2(rows))
                ]
            for record, (dim, need) in zip(result.values(), cache[key]):
                record["dimension"] += dim
                record["additional_points_at_least"] = max(
                    record["additional_points_at_least"], need
                )
        return result
