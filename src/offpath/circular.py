"""Sublattice order from two coherent circular displacement spectra.

Inputs are ideal, absolutely normalised oscillator weights. The full twisted
kernel must be positive definite, including modes with zero projected weight.
The missing-band result is a moment bound, evaluated in floating point.
"""

import numpy as np


def projection(phase, axis=1):
    """Two rows mapping (u_A, u_B) to opposite circular amplitudes."""
    if axis not in (0, 1, 2) or not np.isrealobj(phase) or not np.isfinite(phase):
        raise ValueError("use a Cartesian axis and a finite real phase in radians")
    e, f = np.eye(3)[[(axis + 1) % 3, (axis + 2) % 3]]
    r = np.stack((e - 1j * f, e + 1j * f)) / np.sqrt(2)
    return np.hstack((r, np.exp(1j * phase) * r))


def _reference(parent, ratio, phase, axis):
    k = np.asarray(parent, complex)
    swap = [3, 4, 5, 0, 1, 2]
    if (
        k.shape != (6, 6)
        or not np.isfinite(k).all()
        or not np.allclose(k, k.T.conj(), rtol=0, atol=1e-10)
        or not np.allclose(k, k[swap][:, swap].conj(), rtol=0, atol=1e-10)
        or not 0 < ratio < 1
    ):
        raise ValueError(
            "expected an inversion-related Hermitian parent and mass ratio in (0,1)"
        )
    lam = np.linalg.eigvalsh(k)
    if lam[0] <= 1e-12 * lam[-1]:
        raise ValueError("parent must be positive definite and resolvable")
    # Use x = mean(lambda_parent) / nu**2 to keep the moments dimensionless.
    scale = lam.mean()
    c = projection(phase, axis)
    h = np.linalg.solve(k, scale * c.conj().T)
    delta = 1 / ratio - 1
    g = delta * (abs(h[3:, 0]) ** 2 - abs(h[:3, 0]) ** 2).sum()
    norm = np.vdot(h[:, 0], h[:, 0]).real
    if abs(g) <= 1e-12 * norm:
        raise ValueError("no resolved circular contrast at this phase and axis")
    return scale, g, np.dot(c[0], h[:, 0]).real, norm


def _moments(squared, weights, scale):
    y = np.asarray(squared)
    w = np.asarray(weights)
    if (
        y.ndim != 1
        or w.shape != (len(y), 2)
        or not np.isrealobj(y)
        or not np.isrealobj(w)
        or not np.isfinite(y).all()
        or not np.isfinite(w).all()
        or np.any(y <= 0)
        or np.any(w < 0)
    ):
        raise ValueError("positive squared frequencies and two nonnegative weights per line")
    x = scale / y.astype(float)
    return np.stack((np.ones_like(x), x, x * x)) @ w.astype(float)


def recover(parent, ratio, phase, squared, weights, *, axis=1):
    """Infer signed order from both complete spectra. No composition input is used."""
    scale, g, _, _ = _reference(parent, ratio, phase, axis)
    m = _moments(squared, weights, scale)
    return float((m[2, 0] - m[2, 1]) / g)


def _second(a, b, mass, first):
    """Extrema of the second moment on [a,b] given mass and first moment."""
    if np.isposinf(b):
        if mass < -2e-11 or first < -2e-11:
            raise ValueError("observations exceed a known total moment")
        if mass <= 0:
            if first > 2e-11:
                raise ValueError("nonzero first moment without missing weight")
            return 0.0, 0.0
        return max(first, 0) ** 2 / mass, np.inf
    tol = 2e-11 * max(1, b)
    if mass < -2e-11 or first < a * mass - tol or first > b * mass + tol:
        raise ValueError("missing moments incompatible with the supplied band")
    if mass <= 0:
        return 0.0, 0.0
    mean = np.clip(first / mass, a, b)
    return mass * mean**2, mass * ((a + b) * mean - a * b)


def missing_band(parent, ratio, phase, squared, weights, band, fraction, *, axis=1):
    """Bound signed order using only observed lines, known bulk fraction and optional gap.

    'band' gives the two *frequencies* bounding the missing lines. 'squared'
    contains the squared frequencies outside this gap. 'fraction' is the light
    isotope fraction of the whole sample. No missing line count is needed.
    Pass band=None for arbitrary missing frequencies. The two lower moment
    bounds together give a two-sided order interval even in that case.
    """
    scale, g, first, norm = _reference(parent, ratio, phase, axis)
    m = _moments(squared, weights, scale)
    if not 0 <= fraction <= 1:
        raise ValueError("expected global light fraction in [0,1]")
    if band is None:
        a, b = 0.0, np.inf
    else:
        lo, hi = band
        if not 0 < lo < hi < np.inf:
            raise ValueError("expected a positive frequency band")
        if np.any((np.asarray(squared) >= lo**2) & (np.asarray(squared) <= hi**2)):
            raise ValueError("observations inside the missing band")
        a, b = scale / hi**2, scale / lo**2
    total = 2 * (fraction + (1 - fraction) * ratio)
    center = (fraction + (1 - fraction) / ratio) * norm
    upper = 2 * min(fraction, 1 - fraction)
    lower = -upper
    for i, slope in enumerate((g / 2, -g / 2)):
        bounds = _second(a, b, total - m[0, i], first - m[1, i])
        ends = (m[2, i] + np.array(bounds) - center) / slope
        lower = max(lower, ends.min())
        upper = min(upper, ends.max())
    if lower > upper + 2e-10:
        raise ValueError("no common order is consistent with both spectra")
    if lower > upper:  # Coincident endpoints up to roundoff.
        lower = upper = (lower + upper) / 2
    return float(lower), float(upper)
