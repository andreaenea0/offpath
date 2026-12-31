"""Real, finite force constants in the periodic (cell displacement) gauge."""

import itertools
from dataclasses import dataclass

import numpy as np


def signed_frequency(lam):
    """Signed square root, in THz for squared ordinary frequencies in THz²."""
    return np.sign(lam) * np.sqrt(np.abs(lam))


@dataclass(frozen=True)
class Crystal:
    cell: np.ndarray
    positions: np.ndarray
    masses: np.ndarray
    symbols: tuple[str, ...]


class Model:
    """D(q) = sum_R C_R exp(2 pi i q.R), with one matrix per integer translation."""

    def __init__(self, translations, coefficients, crystal=None):
        raw = np.asarray(translations)
        if np.iscomplexobj(coefficients) or np.iscomplexobj(raw):
            raise ValueError("use real force constants and integer translations")
        if raw.ndim != 2 or not len(raw) or not 1 <= raw.shape[1] <= 3:
            raise ValueError("expected a nonempty array of 1D, 2D or 3D translations")
        if not np.all(np.isfinite(raw)) or np.any(np.abs(raw.astype(float)) > 2**30):
            raise ValueError("translation out of range")
        r = raw.astype(np.int64)
        if not np.array_equal(raw, r) or len(set(map(tuple, r))) != len(r):
            raise ValueError("translations must be unique integer vectors")
        c = np.array(coefficients, dtype=float, copy=True)
        if c.ndim != 3 or c.shape[0] != len(r) or not c.shape[1] or c.shape[1] != c.shape[2]:
            raise ValueError("coefficient shape must be (translations, modes, modes)")
        pairs = dict(zip(map(tuple, r), c))
        if not np.isfinite(c).all() or any(
            not np.array_equal(pairs.get(tuple(-k)), a.T) for k, a in zip(r, c)
        ):
            raise ValueError("require finite C[-R] = C[R].T including the origin")
        self.ndim, self.size = r.shape[1], c.shape[1]
        if crystal is not None and (self.ndim != 3 or len(crystal.masses) * 3 != self.size):
            raise ValueError("need three Cartesian components per atom")
        self.crystal = crystal
        r.flags.writeable = c.flags.writeable = False
        self.r, self.c = r, c

    def matrices(self, q):
        q = np.asarray(q, dtype=float)
        if q.ndim < 1 or q.shape[-1] != self.ndim or not np.isfinite(q).all():
            raise ValueError("invalid wavevector")
        phases = np.exp(2j * np.pi * (q @ self.r.T))
        a = (phases @ self.c.reshape(len(self.c), -1)).reshape(
            *q.shape[:-1], self.size, self.size
        )
        return (a + a.swapaxes(-1, -2).conj()) * 0.5

    def spectrum(self, q):
        """Batched spectrum, ordered from lowest squared frequency to highest."""
        q = np.asarray(q, dtype=float)
        if q.ndim == 1:
            return np.linalg.eigvalsh(self.matrices(q))
        if q.ndim != 2 or len(q) == 0:
            raise ValueError("expected one wavevector or a nonempty list")
        batch = max(1, min(512, 2**19 // (self.size**2 + len(self.r))))
        return np.concatenate(
            [
                np.linalg.eigvalsh(self.matrices(q[i : i + batch]))
                for i in range(0, len(q), batch)
            ]
        )

    def lowest(self, q):
        return self.spectrum(q)[..., 0]

    def mode(self, q):
        values, vectors = np.linalg.eigh(self.matrices(q))
        v = vectors[:, 0]
        v *= np.exp(-1j * np.angle(v[np.argmax(abs(v))]))
        return float(values[0]), v


def square(hidden=True):
    """Optical branch on a square lattice. Coefficients are exact binary fractions."""
    # Form the Laurent polynomial from cos x and cos y by sparse convolution.
    u = {(1, 0): 0.5, (-1, 0): 0.5}
    v = {(0, 1): 0.5, (0, -1): 0.5}
    one = {(0, 0): 1.0}

    def add(a, b, scale=1.0):
        return {r: a.get(r, 0) + scale * b.get(r, 0) for r in a.keys() | b.keys()}

    def mul(a, b):
        out = {}
        for (x, y), c in a.items():
            for (s, t), d in b.items():
                r = (x + s, y + t)
                out[r] = out.get(r, 0) + c * d
        return out

    plus, minus = add(u, v), add(u, v, -1)
    poly = add(one, mul(plus, plus), 0.25)
    if hidden:
        sines = mul(add(one, mul(u, u), -1), add(one, mul(v, v), -1))
        poly = add(poly, mul(sines, mul(minus, minus)), -2)
    keys = sorted(k for k in poly if poly[k])
    return Model(keys, [[[poly[k]]] for k in keys])


def symmetry_path(model):
    """Pairs of (label, coordinates) for each segment in the original basis."""
    s = model.crystal
    if s is None:
        if model.ndim != 2:
            raise ValueError("supply a crystal to generate a 3D path")
        p = [("Γ", [0.0, 0.0]), ("X", [0.5, 0.0]), ("M", [0.5, 0.5]), ("Γ", [0.0, 0.0])]
        return list(itertools.pairwise(p))
    import seekpath

    species = [s.symbols.index(x) + 1 for x in s.symbols]
    data = seekpath.get_path_orig_cell((s.cell, s.positions, species))

    def point(label):
        return (label.replace("GAMMA", "Γ"), list(map(float, data["point_coords"][label])))

    return [(point(a), point(b)) for a, b in data["path"]]
