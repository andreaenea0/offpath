"""A signed interface statistic from four or six 13C line variances."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isfinite, lcm

from dipolar import unit
from layer_control import MIX, body, kernels, lag_one_certificate
from layer_nmr import RADIUS, SCALE


@dataclass(frozen=True)
class Readout:
    # Observable = body coefficient times B + face coefficient times (M+ - M-).
    weight: Q
    lead: Q
    remainder: Q

    @property
    def body_factor(self):
        return 1 - 27 * self.weight / 28

    @property
    def face_factor(self):
        return -3 * self.weight / 7

    @property
    def systematic(self):
        return self.remainder / abs(self.lead)

    @property
    def gain(self):
        """Per-direction sup error in kHz² to error in normalized interface power."""
        return float(abs(self.body_factor) + 2 * abs(self.face_factor)) / abs(self.conversion)

    @property
    def conversion(self):
        return unit(3.567, 10.705) * 1e-6 * float(self.lead) / 2

    def estimate(self, diagonals, faces=None):
        """Use BODY order, then [011], [01-1]. Each entry in kHz²."""
        b = self.body_factor * body(diagonals)
        if self.weight:
            plus, minus = faces
            b += self.face_factor * (plus - minus)
        return float(b) / self.conversion


def readout(six=False, radius=RADIUS):
    # Fixed filter. No dependence on the unknown profile or observed values.
    _, b, z = kernels(radius)
    weight = 1 / MIX if six else Q(0)
    coeff = [(Q(x) - weight * y) / SCALE for x, y in zip(b.coeff, z.coeff, strict=True)]
    err = b.error(1) + abs(weight) * z.error(1)
    residual = sum(j * abs(a) for j, a in enumerate(coeff) if j >= 3)
    return Readout(weight, coeff[1], residual + err)


def interface_interval(diagonals, faces=None, *, error, jump_bound=2):
    """Conservative interval for T given per-direction absolute errors in kHz².

    Supply four body diagonals in BODY order and optionally [011], [01-1].
    Model assumptions and bounds are detailed in docs/interface-nmr.md.
    """
    if not isfinite(error) or error < 0 or not 0 <= jump_bound <= 2:
        raise ValueError("use a finite nonnegative error and 0 <= jump_bound <= 2")
    diagonals = tuple(diagonals)
    faces = tuple(faces) if faces is not None else ()
    if len(diagonals) != 4 or len(faces) not in (0, 2):
        raise ValueError("provide four body diagonals and zero or two face diagonals")
    if any(not isfinite(x) or x < 0 for x in diagonals + faces):
        raise ValueError("expected finite nonnegative second moments")
    lo, hi = -float(jump_bound), float(jump_bound)
    for six in (False, True) if faces else (False,):
        k = readout(six)
        model_error = float(k.systematic) * jump_bound
        if six:
            model_error = min(model_error, 2 * float(lag_one_certificate()[1]))
        width = model_error + k.gain * error
        centre = k.estimate(diagonals, faces)
        lo, hi = max(lo, centre - width), min(hi, centre + width)
    if lo > hi:
        raise ValueError("inconsistent moments, model or error bounds")
    return lo, hi


def power(profile, periodic=True):
    """Signed and total squared jumps per spin, plane zero on A."""
    p = tuple(map(Q, profile))
    if not p or not 0 <= min(p) <= max(p) <= 1 or not sum(p):
        raise ValueError("use physical concentrations with some active spins")
    if periodic:
        p = p * (lcm(2, len(p)) // len(p))
        steps = [(p[i] - p[i - 1]) ** 2 for i in range(len(p))]
    else:
        steps = [(l - r) ** 2 for l, r in zip((0,) + p, p + (0,), strict=True)]
    return (sum(steps[::2]) - sum(steps[1::2])) / sum(p), sum(steps) / sum(p)


def check():
    high, low = Q("0.99"), Q("0.00001")
    signed, total = power([high] * 12 + [low] * 12)
    print("12 planes, single registry", float(signed), float(total))
    for six in (False, True):
        k = readout(six)
        assert k.systematic < Q(".0047" if six else ".032")
        limit = k.systematic * total
        if six:
            lag_gain, absolute = lag_one_certificate()
            assert -k.lead * MIX == lag_gain
            limit = min(limit, 2 * absolute)
        error = float(limit) + k.gain * 0.01
        print(
            "directions",
            6 if six else 4,
            "lead",
            float(k.lead),
            "relative to total",
            float(k.systematic),
        )
        print(
            "kHz² per unit",
            k.conversion,
            "error gain",
            k.gain,
            "0.01 kHz² budget",
            error,
            "minimum majority",
            0.5 + error / (2 * float(total)),
        )


if __name__ == "__main__":
    check()
