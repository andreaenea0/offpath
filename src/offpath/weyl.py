"""Locate and test isolated two-band crossings of a finite phonon model.

Coordinates t are user-defined. The row-vector convention is q = t @ basis,
with q in primitive reciprocal fractions. By default t and q coincide.
"""

from dataclasses import dataclass
from itertools import combinations, product

import numpy as np


@dataclass(frozen=True)
class Crossing:
    point: tuple
    eigenvalue: float
    band: int
    chart: tuple
    chirality: int
    tilt: float
    singular_values: tuple
    gap: float


def _pauli(h):
    """x,y,z and identity components, one column per variable."""
    return np.array(
        [
            h[..., 0, 1].real,
            -h[..., 0, 1].imag,
            (h[..., 0, 0].real - h[..., 1, 1].real) / 2,
            (h[..., 0, 0].real + h[..., 1, 1].real) / 2,
        ]
    )


def _chart(vectors):
    return max(
        combinations(range(len(vectors)), 2),
        key=lambda ij: abs(np.linalg.det(vectors[list(ij)])),
    )


def locate(model, start, band, *, basis=None):
    """Refine a doublet near start. Band is the one-based lower band index.

    Newton iterates solve four real Schur equations for (t, squared frequency).
    Failure is inconclusive. Use weyl_proof.certify for a rigorous local test.
    """
    t = np.array(start, dtype=float)
    b = np.eye(3) if basis is None else np.asarray(basis, float)
    if (
        model.ndim != 3
        or t.shape != (3,)
        or not np.isfinite(t).all()
        or b.shape != (3, 3)
        or not np.isfinite(b).all()
        or np.linalg.det(b) == 0
        or not isinstance(band, int)
        or not 1 <= band < model.size
    ):
        raise ValueError("use finite three-dimensional data and a valid lower band")
    r = 2 * np.pi * model.r @ b.T
    ident = np.eye(model.size)
    k = band - 1
    val, vec = np.linalg.eigh(model.matrices(t @ b))
    lam = np.mean(val[k : k + 2])
    for _ in range(25):
        a = _chart(vec[:, k : k + 2])
        rest = [i for i in range(model.size) if i not in a]
        h = model.matrices(t @ b) - lam * ident
        z = ident[:, a].astype(complex)
        if rest:
            z[rest] = -np.linalg.solve(h[np.ix_(rest, rest)], h[np.ix_(rest, a)])
        phase = np.exp(1j * r @ t)
        grad = np.einsum("r,rj,rkl->jkl", 1j * phase, r, model.c)
        f = _pauli(z.conj().T @ h @ z)
        jac = _pauli(z.conj().T @ np.concatenate((grad, -ident[None])) @ z)
        if np.max(abs(f)) < 1e-10:
            break
        delta = np.linalg.solve(jac, f)
        t -= delta[:3]
        lam -= delta[3]
        val, vec = np.linalg.eigh(model.matrices(t @ b))
    else:
        raise ArithmeticError("crossing unresolved")
    if max(abs(val[k : k + 2] - lam)) > 1e-7:
        raise ArithmeticError("root belongs to different bands")
    v = vec[:, k : k + 2]
    speed = _pauli(v.conj().T @ grad @ v)
    singular = np.linalg.svd(speed[:3], compute_uv=False)
    if singular[-1] < 1e-9 * max(1, singular[0]):
        raise ArithmeticError("singular cone")
    tilt = np.linalg.norm(np.linalg.solve(speed[:3].T, speed[3]))
    return Crossing(
        tuple(map(float, t)),
        float(lam),
        band,
        a,
        int(np.sign(np.linalg.det(speed[:3]))),
        float(tilt),
        tuple(map(float, singular)),
        float(val[k + 1] - val[k]),
    )


def octahedron(depth=0):
    """Unit sphere vertices and outward-oriented triangles, starting with ±x, ±y, ±z."""
    if not isinstance(depth, int) or not 0 <= depth <= 6:
        raise ValueError("use an integer subdivision depth from 0 to 6")
    vertices = list(np.repeat(np.eye(3), 2, axis=0) * np.tile([[1], [-1]], (3, 1)))
    faces = []
    for i, j, k in product(range(2), range(2, 4), range(4, 6)):
        faces.append((i, j, k) if (i + j + k) % 2 == 0 else (i, k, j))
    for _ in range(depth):
        ids = {}

        def split(i, j, ids=ids):
            key = tuple(sorted((i, j)))
            if key not in ids:
                v = vertices[i] + vertices[j]
                ids[key] = len(vertices)
                vertices.append(v / np.linalg.norm(v))
            return ids[key]

        refined = []
        for i, j, k in faces:
            x, y, z = split(i, j), split(j, k), split(k, i)
            refined.extend([(i, x, z), (x, j, y), (z, y, k), (x, y, z)])
        faces = refined
    return np.array(vertices), np.array(faces)


def flux(matrices, faces, band):
    """Discrete oriented flux of the lowest band-dimensional subspace.

    Uses the negative phase of the cyclic overlap product, divided by 2π.
    Returns the sum, smallest link singular value and largest absolute face
    phase. A coarse surface alone cannot certify the enclosed charge.
    """
    a = np.asarray(matrices)
    if (
        a.ndim != 3
        or a.shape[1] != a.shape[2]
        or not len(a)
        or not isinstance(band, int)
        or not 1 <= band < a.shape[1]
        or not np.isfinite(a).all()
        or not np.allclose(a, a.conj().swapaxes(-1, -2), rtol=0, atol=1e-8)
    ):
        raise ValueError("expected Hermitian matrices and a valid band")
    faces = np.asarray(faces)
    if (
        faces.ndim != 2
        or faces.shape[1] != 3
        or not len(faces)
        or faces.dtype.kind not in "iu"
        or faces.min() < 0
        or faces.max() >= len(a)
        or np.any(faces == np.roll(faces, 1, axis=1))
    ):
        raise ValueError("expected triangular faces with valid vertex indices")
    vals, vec = np.linalg.eigh(a)
    if np.min(vals[:, band] - vals[:, band - 1]) < 1e-9:
        raise ArithmeticError("gap closes on the sampled surface")
    frame = vec[:, :, :band]
    loop = frame[faces]
    gram = loop.conj().swapaxes(-1, -2) @ np.roll(loop, -1, axis=1)
    smallest = np.linalg.svd(gram, compute_uv=False).min()
    if smallest < 1e-10:
        raise ArithmeticError("singular overlap")
    phases = -np.angle(np.prod(np.linalg.slogdet(gram)[0], axis=1))
    return float(phases.sum() / (2 * np.pi)), float(smallest), float(abs(phases).max())
