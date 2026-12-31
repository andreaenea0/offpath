"""Two finite, one-sided perturbations hidden by cubic phonon measurements."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product

import numpy as np

from .diamond import DUAL
from .model import Model
from .stability import SCALE

# Orientations in half conventional lattice units and integer normalisations.
# The path version also annihilates W--L. Both have unit gain at their first probe.
MIRROR = ((1, 2, 3), 432, (1, 2, 4), 6)
PATH = ((1, 2, 4), 343, (4, 3, 2), 7)


def alternant(*, path=True):
    """48 signed sites, translated into one fcc lattice before autocorrelation."""
    seed = (PATH if path else MIRROR)[0]
    offset = np.array([int(path), 0, 0])
    for p in permutations(seed):
        inversions = sum(p[i] > p[j] for i, j in [(0, 1), (0, 2), (1, 2)])
        for s in product((-1, 1), repeat=3):
            r = (np.multiply(s, p) - offset) @ DUAL // 2
            yield tuple(r), (-1) ** inversions * s[0] * s[1] * s[2]


def stencil(*, path=True):
    """Integer autocorrelation and positive denominator, in primitive coordinates."""
    result = Counter()
    for (r, a), (s, b) in product(alternant(path=path), repeat=2):
        result[tuple(np.subtract(r, s))] += a * b
    return {r: v for r, v in result.items() if v}, (PATH if path else MIRROR)[1]


def response(q, *, path=True):
    """Normalised squared alternant in closed form, q in primitive coordinates."""
    t = np.pi * (np.asarray(q) @ DUAL)
    x = np.cos(t)
    f = 64 * np.prod(np.sin(t) * (x - np.roll(x, 1, axis=-1)), axis=-1)
    if path:
        return (2 * f * x.sum(axis=-1)) ** 2 / PATH[1]
    return f**2 / MIRROR[1]


def _point(m, n):
    if len(m) != 3 or not all(isinstance(x, (int, np.integer)) for x in (*m, n)) or n <= 0:
        raise ValueError("use three integer numerators and a positive denominator")
    return tuple(map(int, m)), int(n)


def on_mirror(m, n):
    """Exact mirror membership of a rational point m/n."""
    m, n = _point(m, n)
    t = [(sum(m) - 2 * i) % (2 * n) for i in m]
    reduced = {min(i, 2 * n - i) for i in t}
    return 0 in reduced or n in reduced or len(reduced) < 3


def fold(m, n, *, path=True):
    """Integer coefficients of the signed filter folded onto a cyclic cell."""
    m, n = _point(m, n)
    out = [0] * int(n)
    for r, sign in alternant(path=path):
        out[sum(int(i) * int(j) for i, j in zip(m, r)) % int(n)] += sign
    return out


def soften(model, strength, *, path=True):
    """Subtract strength times the normalised filter energy from a periodic model."""
    if model.ndim != 3 or not np.isfinite(strength):
        raise ValueError("expected a 3D fcc model and a finite strength")
    blocks = dict(zip(map(tuple, model.r), model.c, strict=True))
    coeff, den = stencil(path=path)
    for r, v in coeff.items():
        blocks[r] = blocks.get(r, 0) - (strength * v / den) * np.eye(model.size)
    return Model(list(blocks), list(blocks.values()), model.crystal)


def witness(hessian, *, path=True):
    """Exact Rayleigh quotient on a real periodic displacement of unit filter gain."""
    _, _, probe, n = PATH if path else MIRROR
    if path:
        # Rounded transverse displacement, with the cell mean removed exactly.
        f = np.array(
            [
                [3, -5, 2, -3, 6, -3],
                [2, -2, 0, -1, 4, -3],
                [-1, 3, -2, 1, -1, -1],
                [-3, 6, -3, 3, -5, 2],
                [-3, 4, -1, 2, -5, 3],
                [-1, -1, 1, 0, -2, 2],
                [2, -5, 3, -2, 3, -1],
            ],
            dtype=object,
        )
        field = n * f - f.sum(axis=0)
    else:
        u = np.array([-4, 7, 3, 1, 1, 2], dtype=object)
        v = np.array([0, 2, 2, -2, 4, 2], dtype=object)
        field = np.outer([2, 1, -1, -2, -1, 1], u) - np.outer([0, 3, 3, 0, -3, -3], v)

    def energy(r, block):
        shift = int(np.dot(r, probe)) % n
        return (field * (np.roll(field, -shift, axis=0) @ block.T)).sum()

    norm = (field * field).sum()
    coeff, den = stencil(path=path)
    charge = sum(energy(r, np.eye(6, dtype=object) * w) for r, w in coeff.items())
    if charge != den * norm:
        raise ArithmeticError("wrong probe gain")
    return Fraction(sum(energy(r, b) for r, b in hessian.blocks.items()), SCALE * norm)
