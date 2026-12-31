"""Search only. Proofs are checked independently by offpath.stability.

Use cubic orbits to reduce the coefficient equations and remove the mandatory
kernel before alternating reflections. Recover a rational point in that face
by correcting a small set of entries in an integer nullspace basis.
"""

from functools import cache
from itertools import permutations, product
from math import gcd, isqrt, lcm

import numpy as np
from flint import fmpz_mat
from scipy import linalg

from offpath.diamond import DUAL, FCC
from offpath.stability import E


@cache
def orbit(x, y, z, a, b):
    """Signed orbit of a Hessian entry with the initial site reduced to A."""
    members = {}
    for p in permutations(range(3)):
        for sx, sy in product((-1, 1), repeat=2):
            s = (sx, sy, sx * sy)
            i, j = p.index(a), p.index(b)
            w = tuple(t * (x, y, z)[k] for k, t in zip(p, s))
            # Transpose an AB pair, then invert to put its source back at A.
            reverse = w if x % 2 else tuple(-t for t in w)
            for key in [(*w, i, j), (*reverse, j, i)]:
                if key in members and members[key] != s[i] * s[j]:
                    return None, 0, 0
                members[key] = s[i] * s[j]
    first = min(members)
    return first, members[first], 2 * len(members)


def patch(radius):
    r = isqrt(radius)
    return np.array(
        [
            p
            for p in product(range(2 - r, 3 + r), repeat=3)
            if p[0] % 2 == p[1] % 2 == p[2] % 2
            and (sum(p) - 3 * (p[0] % 2)) % 4 == 0
            and sum((x - 2) ** 2 for x in p) <= radius
        ]
    )


def modes(points, vertex):
    """Three translations and the active transverse doublets, in periodic gauge."""
    w = np.zeros((3 * len(points), 17), int)
    for j, p in enumerate(points):
        b = p[0] % 2
        r = (p - b) @ DUAL // 4
        sl = slice(3 * j, 3 * j + 3)
        w[sl, :3] = E
        for ell, h in enumerate([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]):
            phase = (-1) ** int((r @ (FCC @ h // 2)) % 2)
            for k in range(2):
                w[sl, 3 + ell * 2 + k] = phase * (1 - 2 * b * (ell == 0)) * (E[k] - E[2]) * h
        for axis in range(3):
            phase = (-1) ** int((sum(r) - r[axis]) % 2)
            for k in range(2):
                w[3 * j + (axis + 1 + (k ^ b)) % 3, 11 + axis * 2 + k] = phase
    if vertex == "L":
        return w[:, :11]
    if vertex == "X":
        return np.c_[w[:, :3], w[:, 11:]]
    return w


def equations(points, blocks):
    """For each orbit sum signed Gram entries to the required coefficient total."""
    n = 3 * len(points)
    labels = np.zeros((n, n), int)
    signs = np.zeros_like(labels)
    order = {}
    for i, x in enumerate(points):
        for j, y in enumerate(points):
            delta = tuple(map(int, (y - x) * (1 - 2 * (x[0] % 2))))
            for a, b in product(range(3), repeat=2):
                key, sg, _ = orbit(*delta, a, b)
                if sg:
                    labels[3 * i + a, 3 * j + b] = order.setdefault(key, len(order))
                    signs[3 * i + a, 3 * j + b] = sg
    rhs = [0] * len(order)
    for r, block in blocks.items():
        for i, j in product(range(6), repeat=2):
            if not block[i, j]:
                continue
            delta = (2 * np.asarray(r) @ FCC + j // 3 - i // 3) * (1 - 2 * (i // 3))
            key, sg, _ = orbit(*map(int, delta), i % 3, j % 3)
            if key not in order:
                raise ValueError("patch too small or symmetry violation")
            rhs[order[key]] += int(sg) * block[i, j]
    return np.asarray(rhs, dtype=np.int64), labels, signs


def find_interior(w, rhs, labels, signs, den):
    """Douglas–Rachford iteration on the affine slice and shifted PSD cone."""
    q = linalg.null_space(w.T)
    n = q.shape[1]
    a = np.array([q.T @ ((labels == i) * signs) @ q for i in range(len(rhs))]).reshape(
        len(rhs), -1
    )
    u, d, vt = linalg.svd(a, full_matrices=False)
    keep = d > 1e-8
    # Rescale the normalised Hessian to keep the cone margin well resolved.
    z = u[:, keep].T @ (rhs / (den / 16)) / d[keep]
    rows = vt[keep]

    def affine(x):
        return x + (rows.T @ (z - rows @ x.ravel())).reshape(n, n)

    x = affine(np.zeros((n, n)))
    for i in range(301):
        y = affine(x)
        if i % 50 == 0 and np.linalg.eigvalsh(y)[0] > 1e-6:
            return q, y / 16, len(z)
        eig, v = np.linalg.eigh(2 * y - x)
        x += (v * np.maximum(eig, 0.04)) @ v.T - y
        x = (x + x.T) / 2
    raise ArithmeticError("no interior point found, stability unresolved")


def rationalise(w, rhs, labels, signs, den, q, y, rank):
    """Round in an integral kernel basis, then solve the remaining equations over Q."""
    m = q.shape[1]
    null, k = fmpz_mat(w.T.tolist()).nullspace()
    if k != m:
        raise ArithmeticError("inconsistent kernel dimension")
    v = np.array(null.tolist(), dtype=np.int64)[:, :m]
    v //= np.gcd.reduce(v, axis=0)
    change = linalg.pinv(v) @ q
    i, j = np.triu_indices(m)
    a = np.array(
        [
            ((v.T.astype(float) @ ((labels == h) * signs) @ v)[i, j] * (1 + (i != j))).astype(
                int
            )
            for h in range(len(rhs))
        ]
    )
    trial = np.rint((change @ y @ change.T)[i, j] * den).astype(np.int64)
    rows = linalg.qr(a.T, mode="economic", pivoting=True)[2][:rank]
    # Prefer short pivot columns to keep rational denominators small.
    cols = linalg.qr(a[rows] / np.maximum(1, (a * a).sum(0)), mode="economic", pivoting=True)[
        2
    ][:rank]
    residual = rhs - a @ trial
    square = fmpz_mat(a[rows][:, cols].tolist())
    sol = square.solve(fmpz_mat(residual[rows, None].tolist())).entries()
    h = lcm(*(int(x.q) for x in sol))
    x = trial.astype(object) * h
    x[cols] += [int(xi * h) for xi in sol]
    if not np.array_equal(a @ x, rhs.astype(object) * h):
        raise ArithmeticError("no exact affine correction")
    mat = np.zeros((m, m), dtype=object)
    mat[i, j] = mat[j, i] = x
    t = fmpz_mat(v.tolist())
    gram = t * fmpz_mat(mat.tolist()) * t.transpose()
    upper = [[int(gram[i, j]) for j in range(i, len(w))] for i in range(len(w))]
    factor = gcd(den * h, *(v for row in upper for v in row))
    return den * h // factor, [[v // factor for v in row] for row in upper]


def construct(model, vertex, radius):
    points = patch(radius)
    blocks, den = model.vertex_blocks(vertex)
    system = (modes(points, vertex), *equations(points, blocks), den)
    scale, upper = rationalise(*system, *find_interior(*system))
    return {"sites": points.tolist(), "denominator": scale, "upper": upper}
