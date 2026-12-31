"""Exact local energy certificates for a diamond Hessian in the periodic gauge.

All coefficient checks after quantisation use Python integers. The verifier
needs python-flint but neither the optimiser nor its symmetry orbit labels.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np

from .diamond import DUAL, FCC, operations
from .model import Model

SCALE = 10**9
ZERO = (0, 0, 0)
E = np.eye(3, dtype=int)
BONDS = np.vstack((E, E - np.roll(E, 1, axis=0)))
HALF = list(product((0, 1), repeat=3))


def _curvatures():
    """Laurent coefficients of sum |d_v|² and |sum d_v|²."""
    first, total, second = Counter(), Counter(), Counter()
    for v in BONDS:
        d = {tuple(v): 1, ZERO: -2, tuple(-v): 1}
        total.update(d)
        for i, j in product(d, repeat=2):
            first[tuple(np.add(i, j))] += d[i] * d[j]
    for i, j in product(total, repeat=2):
        second[tuple(np.add(i, j))] += total[i] * total[j]
    return first, second


FIRST, SECOND = _curvatures()


def _half_point(blocks, h):
    return sum((1 - 2 * (int(np.dot(r, h)) % 2)) * v for r, v in blocks.items())


@dataclass(frozen=True)
class Hessian:
    """Integer coefficient numerators in units of 10⁻⁹ THz²."""

    blocks: dict
    onsite_shift: int

    @classmethod
    def from_model(cls, model):
        """Round a diamond model and enforce the acoustic sum rule on site."""
        c = model.crystal
        if (
            model.size != 6
            or c is None
            or c.symbols[0] != c.symbols[1]
            or not (
                np.allclose(c.cell, FCC * c.cell[0, 1], atol=1e-8, rtol=0)
                and c.cell[0, 1] > 0
                and np.allclose(c.positions[1] - c.positions[0], 0.25, atol=1e-8, rtol=0)
                and c.masses[0] == c.masses[1]
            )
        ):
            raise ValueError("use the ideal two-site FCC setting with equal masses")
        blocks = {
            tuple(r): np.array(
                [[round(float(x) * SCALE) for x in row] for row in a], dtype=object
            )
            for r, a in zip(model.r, model.c, strict=True)
        }
        total = sum(blocks.values())
        shift = -(total[0, 0] + total[0, 3])
        if ZERO not in blocks or np.any(
            total[:, :3] + total[:, 3:] + shift * np.vstack((E, E))
        ):
            raise ValueError("a common diagonal shift cannot restore translations")
        blocks[ZERO] += shift * np.eye(6, dtype=object)
        return cls(blocks, shift)

    def model(self):
        return Model(list(self.blocks), np.array(list(self.blocks.values()), float) / SCALE)

    @property
    def limits(self):
        """Two exact Rayleigh values, without assuming these modes are lowest."""
        result = []
        for h, p in [((1, 1, 1), [1, -1, 0, -1, 1, 0]), ((0, 1, 1), [0, 1, 0, 0, 0, 1])]:
            u = np.asarray(p, dtype=object)
            y = _half_point(self.blocks, h) @ u
            lam = y[p.index(1)]
            if lam <= 0 or np.any(y != lam * u):
                raise ValueError("expected positive transverse L and X eigenvalues")
            result.append(Fraction(lam, SCALE))
        return tuple(result)

    def vertices(self):
        ell, x = self.limits
        u, v = ell / 48, x / 64
        if not 0 < 3 * v / 4 < u < v:
            raise ValueError("the two constraints must both be active")
        return {"L": (u, 0), "joint": (4 * u - 3 * v, v - u), "X": (0, v / 4)}

    def vertex_blocks(self, vertex):
        """Residual D - aF I - bH I with common denominator 768 * SCALE."""
        a, b = self.vertices()[vertex]
        den = 768 * SCALE
        out = {r: v * 768 for r, v in self.blocks.items()}
        for r in FIRST.keys() | SECOND.keys():
            w = Fraction(den * (a * FIRST[r] + b * SECOND[r]))
            if w.denominator != 1:
                raise ArithmeticError("nonintegral stencil coefficient")
            out[r] = out.get(r, 0) - w.numerator * np.eye(6, dtype=object)
        return out, den


def _patch(record):
    sites = record["sites"]
    upper, scale = record["upper"], record["denominator"]
    n = 3 * len(sites)
    if not (
        type(scale) is int
        and scale > 0
        and n > 0
        and len(upper) == n
        and all(
            len(row) == n - i and all(type(x) is int for x in row)
            for i, row in enumerate(upper)
        )
        and all(
            len(p) == 3 and all(type(x) is int and abs(x) < 10**6 for x in p) for p in sites
        )
        and len(set(map(tuple, sites))) == len(sites)
    ):
        raise ValueError("invalid Gram record")
    g = np.empty((n, n), dtype=object)
    for i, row in enumerate(upper):
        g[i, i:] = g[i:, i] = row
    points = np.asarray(sites, dtype=int)
    basis = points[:, 0] % 2
    cells = (points - basis[:, None]) @ DUAL // 4
    if np.any(2 * cells @ FCC + basis[:, None] != points):
        raise ValueError("patch contains a point outside the diamond lattice")
    return g, scale, cells, basis


def _expand(g, cells, basis):
    """Sum translated patches, then rotate and invert. No orbit reduction."""
    pieces = defaultdict(lambda: np.zeros((3, 3), dtype=object))
    for i, j in product(range(len(cells)), repeat=2):
        pieces[basis[i], basis[j], tuple(cells[j] - cells[i])] += g[
            3 * i : 3 * i + 3, 3 * j : 3 * j + 3
        ]
    out = defaultdict(lambda: np.zeros((6, 6), dtype=object))
    count = 0
    for o, _, shift in operations():
        direct = DUAL @ o @ FCC // 2
        for sign in (-1, 1):
            count += 1
            for (i, j, r), block in pieces.items():
                t = tuple(sign * (direct @ r + (j - i) * shift))
                a, b = (i, j) if sign == 1 else (1 - i, 1 - j)
                out[t][3 * a : 3 * a + 3, 3 * b : 3 * b + 3] += o @ block @ o.T
    return out, count


def _check_positive(g, scale, cells, basis):
    """Reserve a strictly positive cost for differences across two cells."""
    from flint import fmpz_mat

    h = g * 100000
    indices = {(b, *r): i for i, (b, r) in enumerate(zip(basis, cells, strict=True))}
    for b, v in product((0, 1), E):
        for i, r in enumerate(cells):
            j = indices.get((b, *(r + 2 * v)))
            if b == basis[i] and j is not None:
                for k in range(3):
                    a, c = 3 * i + k, 3 * j + k
                    h[a, a] -= scale
                    h[c, c] -= scale
                    h[a, c] += scale
                    h[c, a] += scale
                break
        else:
            raise ValueError("patch lacks a required two-cell difference")
    # Real symmetric H. Any negative eigenvalue gives a positive root of
    # det(tI+H), impossible if all coefficients are nonnegative.
    divisor = gcd(*h.flat) or 1
    coeffs = fmpz_mat((-h // divisor).tolist()).charpoly().coeffs()
    if any(x < 0 for x in coeffs):
        raise ArithmeticError("indefinite residual Gram matrix")


def verify_vertex(hessian, vertex, record):
    """Prove nonnegativity on the entire torus and count all soft modes."""
    from flint import fmpz_mat

    target, den = hessian.vertex_blocks(vertex)
    g, scale, cells, basis = _patch(record)
    assembled, count = _expand(g, cells, basis)
    for r in assembled.keys() | target.keys():
        if np.any(assembled.get(r, 0) * den != target.get(r, 0) * (count * scale)):
            raise ArithmeticError(f"coefficient mismatch at {r}")
    _check_positive(g, scale, cells, basis)
    for h in HALF:
        nullity = 6 - fmpz_mat(_half_point(target, h).tolist()).rank()
        active = "X" if sum(h) == 2 else "L"
        expected = 3 if h == ZERO else 2 * (vertex in ("joint", active))
        if nullity != expected:
            raise ArithmeticError(f"unexpected nullity at {h}/2")
    return len(cells)
