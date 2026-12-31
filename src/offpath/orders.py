"""Bounds from the complex ionic 111, 333 and 555 coefficients of diamond."""

import numpy as np


def _channels(values, error):
    if not np.isfinite(error) or error < 0:
        raise ValueError("use a nonnegative absolute error")
    f = np.asarray(values, dtype=complex)
    if (
        f.shape not in ((2,), (3,))
        or not np.isfinite(f).all()
        or np.any(abs(f) > 1 + error + 1e-12)
    ):
        raise ValueError("supply normalized 111, 333 and optionally 555 coefficients")
    # Phase on the second site at the three orders is -i, +i, -i.
    return np.array([f.real, f.imag * np.array([-1, 1, -1])[: len(f)]])


def _interval(lower):
    a, b = np.maximum(0, lower)
    if a + b > 1 + 1e-12:
        raise ValueError("data incompatible with the model and error budget")
    return float(2 * a - 1), float(1 - 2 * b)


def gaussian(f111, f333, *, error=0.0):
    """Bound signed inverse-mass contrast for mixtures of centred Gaussians.

    Each component may have a different projected variance. 'error' bounds
    each normalized complex coefficient in modulus. The return value is
    dimensionless and precedes division by the isotope gain.
    """
    x, y = _channels([f111, f333], error).T
    if np.any((x < -error) | (y < -error) | (y > x + 2 * error + 1e-14)):
        raise ValueError("inconsistent Gaussian attenuations")
    u = np.maximum(0, x - error)
    v = np.maximum(0, y + error)
    if np.any((u > 0) & (v == 0)):
        raise ValueError("vanishing ninth moment with nonzero first moment")
    ratio = np.divide(u, v, out=np.zeros_like(u), where=v > 0)
    lower = u * np.maximum(1, ratio) ** (1 / 8)
    return _interval(lower)


def _minorant(c):
    """Coefficients of a polynomial P with P(c)=P(1)=1 and P'(c)=0."""
    d = 2 * c**3 * (1 + c) ** 2
    a = c * c * (2 * c**3 + 4 * c * c + 6 * c + 3) / d
    b = -(4 * c**3 + 3 * c * c + 2 * c + 1) / d
    k = (2 * c + 1) / d
    return np.array([a + 3 * b / 4 + 10 * k / 16, b / 4 + 5 * k / 16, k / 16])


def _lower(row, error):
    x, h = row[:2]
    u = (3 * x + h) / 4
    # Candidate polynomials are valid everywhere on [-1,1], even when
    # their parameters were chosen from noisy data. Keep the best bound.
    r = np.sqrt(np.clip(u / x, 0.25, 1.0)) if x > 0 else 1.0
    p = np.array([3 / (2 * r) - 3 / (8 * r**3), -1 / (8 * r**3)])
    best = max(x - error, p @ row[:2] - error * abs(p).sum())
    if len(row) == 3:
        v = (10 * x + 5 * h + row[2]) / 16
        t = np.sqrt(np.clip((u - v) / (x - u), 0.25, 1.0)) if x > u else 1.0
        q = _minorant(t)
        best = max(best, q @ row - error * abs(q).sum())
    return best


def symmetric(f111, f333, f555=None, *, error=0.0):
    """Bound the same contrast for even displacement laws along [111].

    Sublattice distributions must be even separately after inverse-mass
    weighting. A zero mean alone does not suffice. No variance is required.
    """
    values = [f111, f333] if f555 is None else [f111, f333, f555]
    return _interval([_lower(row, error) for row in _channels(values, error)])
