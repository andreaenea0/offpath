"""Sign intervals from tetrahedral averages of complex ionic Fourier data.

Each row contains one positive diffraction order along four oriented body
diagonals. No sublattice symmetry or Gaussian displacement law is required.
The input moment bound is external to these Fourier measurements.
"""

from dataclasses import dataclass
from math import ceil, floor, prod, sqrt
from operator import index

import numpy as np

DIAGONALS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
SCALE = 10_000_000


@dataclass(frozen=True)
class ThermalRule:
    """Integer coefficients over SCALE. See docs/thermal-bound.md."""

    orders: tuple[int, ...]
    weights: tuple[int, ...]
    linear: int
    power: int
    constant: int
    tail: int

    @property
    def transfers(self):
        """Oriented integer indices in order-major layout, shape (orders,4,3)."""
        return np.array(self.orders)[:, None, None] * np.array(DIAGONALS)

    @property
    def noise(self):
        """Absolute error amplification per normalized complex coefficient."""
        return (
            sum(
                abs(a) * (sqrt(2) if n % 2 else 1)
                for a, n in zip(self.weights, self.orders, strict=True)
            )
            / SCALE
        )

    def moment_cap(self, scale_squared):
        """Return (p-1)!! times scale_squared**(p/2).

        This parameterizes a moment cap. A bound on the variance alone
        does not justify using this formula.
        """
        if not np.isfinite(scale_squared) or scale_squared < 0:
            raise ValueError("use a finite nonnegative scale")
        return prod(range(1, self.power, 2)) * scale_squared ** (self.power // 2)

    def estimate(self, values):
        """Signed inverse-mass contrast before division by the isotope gain."""
        f = np.asarray(values, dtype=complex)
        if f.shape != (len(self.orders), 4) or not np.isfinite(f).all():
            raise ValueError("one finite coefficient per order and oriented diagonal")
        n = np.array(self.orders)
        f = f.mean(axis=1)
        j = np.where(n % 2 == 0, f.imag, f.real + np.where(n % 4 == 1, f.imag, -f.imag))
        return float(np.dot(j, self.weights) / SCALE)

    def interval(self, values, *, moment, error=0.0):
        """Enclose assigned-site contrast under an external raw phase moment bound.

        'moment' bounds the average of |xi|**power over four directions and
        the inverse-mass-weighted site law. 'error' bounds each complex
        Fourier error in modulus. Floating-point roundoff is not included.
        """
        if not np.isfinite([moment, error]).all() or moment < 0 or error < 0:
            raise ValueError("invalid moment or error allowance")
        center = self.estimate(values)
        if np.max(np.abs(np.asarray(values, dtype=complex))) > 1 + error + 1e-12:
            raise ValueError("expected normalized Fourier coefficients")
        radius = (self.constant + self.tail * moment) / SCALE + self.noise * error
        return center - radius, center + radius

    def counts(self, values, *, moment, error, sites, gain):
        """Recover the light-isotope counts on A and B at fixed 50:50 composition.

        Return None on ambiguity and raise ValueError on an empty count set.
        'gain' is the difference of the two isotope masses divided by their sum.
        As with interval(), floating-point roundoff is outside the error budget.
        """
        sites = index(sites)
        if sites <= 0 or sites % 2 or not (0 < gain < 1):
            raise ValueError("use a positive even site count and a gain between 0 and 1")
        lo, hi = self.interval(values, moment=moment, error=error)
        first = max(0, ceil((1 + lo / gain) * sites / 4))
        last = min(sites // 2, floor((1 + hi / gain) * sites / 4))
        if last < first:
            raise ValueError("no compatible isotope count")
        return (first, sites // 2 - first) if first == last else None


SEVEN = ThermalRule(
    (1, 3, 4, 5, 7),
    (11913259, -2294057, -2113077, 412428, -31517),
    -12622542,
    8,
    230,
    3233000,
)
EIGHT = ThermalRule(
    (1, 3, 4, 5, 7, 8),
    (12083172, -2617705, -2624684, 614031, -79576, -36587),
    -12771699,
    10,
    85,
    2585000,
)
