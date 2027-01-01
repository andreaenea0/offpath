"""Angular second moments for diamond. See docs/dipolar.md for the two ensembles.

The infinite-lattice enclosures are rational. SI scale conversions at the end
are illustrative and use floating point. No fitted input or spectrum required.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, isqrt, pi, sqrt

SCALE = 10**20
RADIUS = 128
CANCEL = Q(41114, 100000)


@dataclass(frozen=True)
class Ball:
    """Rational centre and absolute radius."""

    value: Q
    error: Q

    def __add__(self, other):
        return Ball(self.value + other.value, self.error + other.error)

    def __sub__(self, other):
        return self + other * (-1)

    def __mul__(self, factor):
        if isinstance(factor, Ball):
            return Ball(
                self.value * factor.value,
                self.error * abs(factor.value)
                + abs(self.value) * factor.error
                + self.error * factor.error,
            )
        return Ball(self.value * factor, self.error * abs(factor))

    def __truediv__(self, other):
        lower = abs(other.value) - other.error
        if lower <= 0:
            raise ZeroDivisionError("denominator can vanish")
        v = self.value / other.value
        return Ball(v, (self.error + abs(v) * other.error) / lower)

    def inside(self, low, high):
        return Q(low) < self.value - self.error and self.value + self.error < Q(high)

    def __str__(self):
        # Include the displayed centre's rounding error in the printed radius.
        digits = 10**9
        centre = round(self.value * digits)
        radius = ceil(self.error * digits + abs(self.value * digits - centre))
        return f"{centre / digits:.9f} ± {radius / digits:.9f}"


def tail(radius, same=False):
    """Bound the omitted sum of 2(8/r²)^3 using disjoint balls."""
    d = Q(7, 5) if same else Q(6, 7)
    if radius <= d:
        raise ValueError("cutoff too small")
    return 1024 * (1 + d / radius) ** 6 / (d * (radius - d)) ** 3


@dataclass(frozen=True)
class Sums:
    pure: tuple[Ball, Ball]
    plus: tuple[Ball, Ball]
    minus: tuple[Ball, Ball]
    quarter: tuple[Ball, Ball]
    layers: tuple[tuple[int, int], ...]
    fcc_error: Q

    def bound(self, c):
        """Correction for [111] + c [100], uniformly in the stacking variable."""
        terms = [Q(b + c * a, SCALE) for a, b in self.layers]
        return Ball(terms[0], sum(map(abs, terms[1:])) + (1 + abs(c)) * self.fcc_error)

    def ordered(self):
        """The X point (u=0) represents one compliant texture."""
        return tuple(
            Ball(Q(sum(t[i] for t in self.layers), SCALE), self.fcc_error) for i in range(2)
        )


def lattice(radius=RADIUS):
    """Enumerate A→A and A→B displacements in cubic quarter-cell units."""
    layers = [[0, 0] for _ in range(radius // 2 + 1)]
    pure, same, cross, quarter = [[0, 0] for _ in range(4)]
    total = 0
    for x in range(-radius, radius + 1):
        for y in range(-radius + (radius + x) % 2, radius + 1, 2):
            left = radius**2 - x * x - y * y
            if left < 0:
                continue
            limit = isqrt(left)
            odd = x % 2
            # Relative to A, the even coordinates sum to 0 mod 4 and odd to 3.
            z0 = -limit + (limit + 3 * odd - x - y) % 4
            for z in range(z0, limit + 1, 4):
                t = x * x + y * y + z * z
                if not t:
                    continue
                total += 1
                q = x * x * y * y + z * z * (x * x + y * y)
                den = t**5
                a = (2 * t * t - 6 * q) * (512 * SCALE) // den
                b = 4 * q * (512 * SCALE) // den
                pure[0] += a
                pure[1] += b
                phase = 1 - 2 * (((x + y + z - 3 * odd) // 4) % 2)
                if odd:
                    cross[0] += phase * a
                    cross[1] += phase * b
                else:
                    same[0] += phase * a
                    same[1] += phase * b
                    wave = (1, 0, -1, 0)[((-x + y + z) // 4) % 4]
                    quarter[0] += wave * a
                    quarter[1] += wave * b
                    column = layers[abs(y) // 2]
                    parity = 1 - 2 * ((x // 2) % 2)
                    column[0] += parity * a
                    column[1] += parity * b
    # Every signed sum has at most total terms of floor error, including
    # across all Fourier layers taken together.
    error = tail(radius) + Q(total, SCALE)
    fcc = tail(radius, True) + Q(total, SCALE)

    def pair(values, radius):
        return tuple(Ball(Q(v, SCALE), radius) for v in values)

    return Sums(
        pair(pure, error),
        pair([s + c for s, c in zip(same, cross, strict=True)], error),
        pair([s - c for s, c in zip(same, cross, strict=True)], error),
        pair(quarter, fcc),
        tuple(map(tuple, layers)),
        fcc,
    )


def mixture(sums):
    """Enclose the unique barycentric coordinates of X in the violating triangle."""

    def det(v, w):
        return v[0] * w[1] - v[1] * w[0]

    def relative(v):
        return tuple(x - y for x, y in zip(v, sums.quarter, strict=True))

    a, b, p = map(relative, (sums.plus, sums.minus, sums.ordered()))
    area = det(a, b)
    u = det(p, b) / area
    v = det(a, p) / area
    return u, v, Ball(Q(1), Q(0)) - u - v


def unit(a_angstrom, gamma_mhz):
    """Frequency-variance scale in Hz², gamma_mhz is |gamma|/(2 pi) in MHz/T."""
    r = a_angstrom * 1e-10 / sqrt(2)
    return (
        0.75 * 1e-7 * 1.054571817e-34 * (2 * pi * gamma_mhz * 1e6) ** 2 / (2 * pi * r**3)
    ) ** 2


def check():
    s = lattice()
    a, b = s.pure
    for name, pair in (
        ("Pure", s.pure),
        ("X", s.ordered()),
        ("L+", s.plus),
        ("L-", s.minus),
        ("Q", s.quarter),
    ):
        print(name, *map(str, pair))
    for c in (-1, CANCEL):
        reference = b + a * c
        deviation = s.bound(c)
        ratio = deviation / reference
        print(f"c={c}, correction {deviation}, fractional shift {ratio}")
        if c == -1:
            assert ratio.inside("-0.0334", "-0.0224")
        else:
            assert ratio.inside("-0.03498", "-0.03497")
    weights = mixture(s)
    print("Violating mixture (L+, L-, Q)", *map(str, weights))
    assert all(w.inside("0.1", "0.6") for w in weights)

    moments = [float(v.value) for v in (a, (a + b * 3) * Q(1, 4), b)]
    si = [m * unit(5.431, 8.465) / 1e4 for m in moments]
    print("Si theoretical M₂ in (100 Hz)²", *si)
    assert all(abs(m / ref - 1) < 0.007 for m, ref in zip(si, [5.86, 36.9, 47.3], strict=True))
    scale = unit(3.567, 10.705) / 1e6
    print("Carbon pure rms kHz", *[sqrt(m * scale) for m in moments])
    print("Carbon 50% independent difference in kHz²", float((b - a).value) * scale / 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
