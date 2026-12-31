"""Bounds for the diamond basin contrast from complex ionic Fourier coefficients.

Conventional cubic coordinates t = 2*pi*r/a, F(g) = E[exp(+i g.t)].
The probability measure includes inverse-mass weights. A bound on the
probability of crossing a basin boundary is needed for fixed site labels.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations, product
from math import comb

import numpy as np


@dataclass(frozen=True)
class Stencil:
    g: np.ndarray
    p: np.ndarray
    v: np.ndarray

    @property
    def cost(self):
        """Absolute error amplification, counting both members of conjugate pairs."""
        mask = np.any(self.g != 0, axis=1)
        # Bound each endpoint directly. On overlapping supports this retains
        # the relative phase between the two rows.
        return float(max(abs(self.p[mask] + sign * self.v[mask]).sum() for sign in (-1, 1)))

    def interval(self, values, *, error=0.0, leakage=0.0):
        """Return the contrast interval, before any division by isotope contrast.

        'error' bounds each normalised nonconstant complex coefficient in modulus.
        'leakage' covers basin errors or the local outside_budget allowance.
        These are deterministic allowances, not standard errors.
        """
        f = np.asarray(values, dtype=complex)
        if f.shape != self.p.shape or not np.isfinite(f).all():
            raise ValueError("one finite complex coefficient required per transfer")
        if not np.isfinite([error, leakage]).all() or error < 0 or leakage < 0:
            raise ValueError("invalid error or leakage bound")
        if abs(f[len(f) // 2] - 1) > 1e-12:
            raise ValueError("expected F(0)=1")
        if np.max(abs(f)) > 1 + error + 1e-12:
            raise ValueError("coefficients exceed the normalised mass")
        if np.max(abs(f - f[::-1].conj())) > 2 * error + 1e-12:
            raise ValueError("inconsistent conjugate pairs")
        center = np.dot(self.p, f).real
        witness = np.dot(self.v, f).real
        budget = error * self.cost
        if witness < -budget - leakage - 1e-12:
            raise ValueError("negative concentration witness outside the error budget")
        radius = max(0.0, witness + budget + leakage)
        return float(center - radius), float(center + radius)


def _multiply(a, b):
    result = {}
    for (i, j, k), x in a.items():
        for (u, v, w), y in b.items():
            key = i + u, j + v, k + w
            result[key] = result.get(key, 0) + x * y
    return {g: c for g, c in result.items() if c}


@lru_cache(maxsize=3)
def stencil(degree=3):
    """Fourier rows of the flat sign polynomial and of the observable witness.

    Integer Laurent arithmetic throughout the convolutions, followed by
    conversion to floating point. Both signs of each transfer are returned.
    """
    if not isinstance(degree, int) or degree not in (1, 2, 3):
        raise ValueError("implemented degrees are 1, 2 and 3")
    origin = (0, 0, 0)
    # 8p = 8(product cos - product sin). 12(4D/3) = 12 - 4 sum cos(2x)cos(2y).
    p = {(i, j, k): 1 - 1j * i * j * k for i, j, k in product((-1, 1), repeat=3)}
    witness = {g: -1 for g in product((-2, 0, 2), repeat=3) if g.count(0) == 1}
    witness[origin] = 12
    y = {g: -c for g, c in _multiply(p, p).items()}
    y[origin] = y.get(origin, 0) + 64
    power = p
    weights = {}
    v = {origin: 1}
    for j in range(degree):
        if j:
            power = _multiply(power, y)
        for g, coeff in power.items():
            weights[g] = weights.get(g, 0) + coeff * comb(2 * j, j) / (8 * 256**j)
        v = _multiply(v, witness)
    return _assemble(weights, {g: c / 12**degree for g, c in v.items()})


def _assemble(weights, v):
    points = sorted(g for g in (weights.keys() | v.keys()) if weights.get(g) or v.get(g))
    result = Stencil(
        np.array(points, dtype=int),
        np.array([weights.get(g, 0) for g in points], complex),
        np.array([v.get(g, 0) for g in points], complex),
    )
    for a in (result.g, result.p, result.v):
        a.flags.writeable = False
    return result


# Representatives of the tetrahedral orbits, each with sum = 3 mod 4.
# The zero weight is retained for the lower-bound calculation.
STARS = ((1, 1, 1), (3, 1, -1), (3, 3, 1), (5, 1, 1), (3, 3, -3), (5, 3, -1), (5, 3, 3))
WEIGHTS = (2808, -405, -576, 81, 77, 0, 63)
SCALE = 2048


SHARP_STARS = ((0, 0, 0), (2, 2, 0), (4, 0, 0), (4, 2, 2), (4, 4, 0), (6, 2, 0), (4, 4, 4))
SHARP_WEIGHTS = (8, -15, 1, 8, 0, -1, -1)


@lru_cache(maxsize=1)
def compact():
    """Sixth-order contrast at squared radius 43 and sharp bound at 48.

    The exact checks of both polynomials are in research/recoil_aperture.py
    and research/recoil_sharp.py. The phase convention is exp(+i g.t).
    """
    p = _orbits(STARS, WEIGHTS, SCALE, -1)
    v = _orbits(SHARP_STARS, SHARP_WEIGHTS, 8, 1)
    return _assemble(p, v)


# Orbit mean F with h+k+l = 3 (mod 4) for odd indices. Rows use Re F + Im F
# for a contrast and Re F - Im F for a symmetric bound. For even indices,
# use the component with the requested parity under site interchange.
LOCAL_STARS = (
    (0, 0, 0),
    (1, 1, 1),
    (2, 0, 0),
    (2, 2, 0),
    (3, 1, -1),
    (2, 2, 2),
    (4, 0, 0),
    (3, 3, 1),
    (4, 2, 0),
    (4, 2, 2),
    (3, 3, -3),
    (5, 1, 1),
)
LOCAL_ROWS = {
    # (contrast numerators, denominator, witness numerators, denominator)
    "all": (
        (0, -108, 141, 0, -72, 40, 0, -12, 15, 0, 0, 0),
        4,
        (999, -2016, 0, 1269, 0, -576, -63, -288, 0, 99, 0, 0),
        8,
    ),
    "allowed": (
        (0, 639, 0, 0, 135, 0, 0, -459, 0, 504, 161, 36),
        512,
        (1264, -1863, 0, 0, 405, 0, 0, 891, 0, -1008, 203, 108),
        70,
    ),
}


def _orbits(stars, weights, denom, parity):
    row = {}
    for star, weight in zip(stars, weights, strict=True):
        if not weight:
            continue
        if star[0] % 2:
            phase = 1 + parity * 1j
        else:
            phase = 1 if (-1) ** (sum(star) // 2) == parity else -1j
        orbit = {
            (i * x, j * y, k * z)
            for x, y, z in permutations(star)
            for i, j, k in product((-1, 1), repeat=3)
            if i * j * k == 1
        }
        amp = weight * phase / (2 * denom * len(orbit))
        for g in orbit:
            neg = tuple(-i for i in g)
            row[g] = row.get(g, 0) + amp
            row[neg] = row.get(neg, 0) + amp.conjugate()
    return row


@lru_cache(maxsize=2)
def local(transfers="allowed"):
    """Bounds with a support prior on the eight physical diamond sites.

    Each Cartesian displacement from its assigned site must be strictly
    smaller than a/8. For a known outside probability use outside_budget().
    'all' needs coefficients at systematic absences of ideal diamond.
    """
    if transfers not in LOCAL_ROWS:
        raise ValueError("use 'allowed' or 'all'")
    q, dq, w, dw = LOCAL_ROWS[transfers]
    return _assemble(_orbits(LOCAL_STARS, q, dq, -1), _orbits(LOCAL_STARS, w, dw, 1))


def outside_budget(rule, probability):
    """Additive local-rule radius for probability outside assigned cubes.

    Bound |site sign - Q| - W there by 1 + ||Q||_1 + ||W||_1.
    """
    if not 0 <= probability <= 1:
        raise ValueError("outside probability must lie in [0,1]")
    return float(probability * (1 + abs(rule.p).sum() + abs(rule.v).sum()))
