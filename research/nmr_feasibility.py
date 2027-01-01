"""Calibration checks for the seven-direction dipolar NMR test.

See docs/nmr-feasibility.md. Lattice enclosures use exact fractions. Conversions
to physical units and the illustrative uncertainty budgets use floating point.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import asin, degrees, pi, radians, sqrt

from dipolar import Ball, lattice, unit
from pair_nmr import INTERCEPT, LAMBDA

# Jensen, Phys. Rev. B 52, 9611 (1995), Sec. III B and Table III.
# Direction order [100], [110], [111]. These are rms widths in kHz.
THEORY = (1.3710, 3.4294, 3.8800)
MEASURED = (2.1, 4.5, 5.0)
JENSEN = unit(3.5666, 6726.1 * 1e4 / (2 * pi * 1e6)) / 1e6
NOMINAL = unit(3.567, 10.705) / 1e6


def powder(a, b):
    """Spherical average from the three axis and four diagonal means."""
    return (a * 2 + b * 3) * Q(1, 5)


def attenuation(rotation):
    """Multiplier of B - A for a cubic response and a rigid frame rotation."""
    return (5 * sum(x**4 for row in rotation for x in row) - 9) / 6


def powder_drift(mean, max_degrees):
    """Conservative extra error from nonrigid angular deviations for any texture."""
    if mean < 0 or max_degrees < 0:
        raise ValueError("use a nonnegative variance and angular error")
    return (35 / 4) * mean * radians(max_degrees)


def historical(sums):
    """Pure diamond control, including half of the last displayed experimental digit."""
    a, b = sums.pure
    widths = [sqrt(JENSEN * float(v.value)) for v in (a, (a + b * 3) * Q(1, 4), b)]
    observed_span = (MEASURED[2] - 0.05) ** 2 - (MEASURED[0] + 0.05) ** 2
    ideal_span = b - a
    excess = observed_span - JENSEN * float(ideal_span.value + ideal_span.error)
    return widths, excess


def drops(sums):
    """Relative reductions for every perfect texture, contrast then powder mean."""
    a, b = sums.pure
    contrast_drop = sums.bound(-1) * (-1) / (b - a)
    powder_drop = sums.bound(Q(2, 3)) * Q(-3, 5) / powder(a, b)
    return contrast_drop, powder_drop


def equivalent(sums, target):
    """Matching independent fraction and extra variance on the target, in C/2 units."""
    a, b = sums.pure
    x, y = target
    change = (y - x) / (b - a)
    return (Ball(Q(1), Q(0)) + change) * Q(1, 2), a * change - x


@dataclass(frozen=True)
class Budget:
    """Absolute errors in kHz² on each family and on the remaining nuisance term."""

    scale: float
    axis: float
    diagonal: float
    nuisance: float
    degrees_off: float

    def margin(self, sums, use_powder=False):
        """Guaranteed separation of the two predicted ranges, in nominal kHz²."""
        a, b = sums.pure
        if use_powder:
            reference = powder(a, b)
            drop = 0.0352
            loss = 0.0
            error = powder(self.axis, self.diagonal) + self.nuisance
        else:
            reference = b - a
            drop = 0.0224
            loss = 10 / 3 * radians(self.degrees_off) ** 2
            error = self.axis + self.diagonal + self.nuisance
        if min(self.scale, self.axis, self.diagonal, self.nuisance, self.degrees_off) < 0:
            raise ValueError("use nonnegative uncertainty bounds")
        if self.scale >= 1 or loss >= 1:
            raise ValueError("scale or angle outside the small-error regime")
        lower = float(reference.value - reference.error) * (1 - self.scale) * (1 - loss)
        upper = float(reference.value + reference.error) * (1 + self.scale) * (1 - drop)
        return NOMINAL * (lower - upper) / 2 - 2 * error


def false_positive(sums, rho):
    """Offset or axial misalignment mimicking the pair bound in an independent sample."""
    a, b = sums.pure
    target = float(12 * Q(rho) - INTERCEPT) * NOMINAL / 2
    gap = float((b - a).value) * NOMINAL / 2
    coeff = float(LAMBDA)
    leverage = (3 + 2 * coeff) / 5
    variance = target / (1 - coeff)
    sine_squared = 6 * target / (5 * gap * leverage)
    return target, 1000 * sqrt(variance), degrees(asin(sqrt(sine_squared))) / 2


def check():
    sums = lattice()
    measured_theory, excess = historical(sums)
    print("Jensen inputs, rms kHz", measured_theory)
    print("Excess span after display allowance, kHz²", excess)
    assert all(abs(x / y - 1) < 0.00003 for x, y in zip(measured_theory, THEORY, strict=True))
    assert excess > 6.70

    contrast, isotropic = drops(sums)
    assert contrast.inside("0.0224", "0.0334")
    assert isotropic.inside("0.0352", "0.0369")
    print("Fractional reductions", contrast, isotropic)
    a, b = sums.pure
    for name, reference, drop in [
        ("G", b - a, contrast),
        ("I", powder(a, b), isotropic),
    ]:
        print(name, "reference", float(reference.value) * NOMINAL / 2, "kHz²")
        print(
            "minimum separation",
            float((reference * drop).value - (reference * drop).error) * NOMINAL / 2,
            "kHz²",
        )

    p, extra = equivalent(sums, sums.ordered())
    assert p.inside("0.4833", "0.4888")
    print("X, matching p", p, "added rms Hz", sqrt(float(extra.value) * NOMINAL / 2) * 1000)
    for angle in (0, 2, 3, 5):
        budget = Budget(0.002, 0.01, 0.01, 0.02, angle)
        print(f"G margin at {angle} degrees", budget.margin(sums))
    print("I margin", Budget(0.002, 0.01, 0.01, 0.06, 0).margin(sums, True))
    print(
        "Nonrigid drift allowance", powder_drift(float(powder(a, b).value) * NOMINAL / 2, 0.02)
    )
    for rho in ("0.50", "0.55", "0.60"):
        print(
            "Pair test at", rho, "shift kHz², rms Hz, angle degrees", false_positive(sums, rho)
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
