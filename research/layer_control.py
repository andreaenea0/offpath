"""Rank-two projection for [100] isotope profiles. See docs/layer-control.md."""

from bisect import bisect_right
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, lcm

from dipolar import Ball, unit
from layer_nmr import RADIUS, SCALE, Kernel, scale, specimen

# Unnormalised directions. Each opposite pair is measured once.
DIRECTIONS = (
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 1, 0),
    (1, -1, 0),
    (1, 0, 1),
    (1, 0, -1),
    (0, 1, 1),
    (0, 1, -1),
)
WEIGHTS = tuple(Q(i, 14) for i in (10, -5, -5, 2, 2, 2, 2, -4, -4))
BODY = ((1, 1, 1), (1, -1, -1), (1, 1, -1), (1, -1, 1))
MIX = Q("0.3138")  # Near cancellation of the x=3 plane sum, see lag_one_certificate.


def project(moments):
    """The nine central second moments in DIRECTIONS order, any common units."""
    return sum(a * b for a, b in zip(WEIGHTS, moments, strict=True))


def body(moments):
    """Signed four-direction contrast, in BODY order."""
    a, b, c, d = moments
    return Q(1, 4) * (a + b - c - d)


def off_diagonal(moments):
    """yz component of the quadrupole, in DIRECTIONS + BODY order."""
    return Q(3, 7) * (moments[7] - moments[8]) + Q(27, 28) * body(moments[9:])


def vectors(radius):
    """Eight translated conventional-cell grids. Each site is counted once."""
    if radius < 4:
        raise ValueError("use a radius of at least four")
    for a, b, c in [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]:
        for odd in (0, 1):
            for x in range(-radius + (radius + a + odd) % 4, radius + 1, 4):
                limit = isqrt(radius**2 - x * x)
                for y in range(-limit + (limit + b + odd) % 4, limit + 1, 4):
                    stop = isqrt(radius**2 - x * x - y * y)
                    for z in range(-stop + (stop + c + odd) % 4, stop + 1, 4):
                        t = x * x + y * y + z * z
                        if t:
                            yield x, y, z, t


@lru_cache(None)
def kernels(radius):
    """Only the first Kernel has the scalar correlations used by Kernel.film."""
    diag, body_coeff, yz = ([0] * (radius + 1) for _ in range(3))
    count = 0
    for x, y, z, t in vectors(radius):
        diag[abs(x)] += (512 * 6 * SCALE * (3 * x * x - t)) // (7 * t**4)
        # An odd positive x step out of an A plane. Double for reversed pairs.
        if x > 0 and x % 2:
            body_coeff[x] += (2 * 512 * 8 * SCALE * x * x * y * z) // t**5
            yz[x] += (2 * 512 * 18 * SCALE * y * z) // (7 * t**4)
        count += 1
    return tuple(Kernel(tuple(a), count) for a in (diag, body_coeff, yz))


def kernel(radius=RADIUS):
    return kernels(radius)[0]


def lag_one_certificate(radius=RADIUS):
    """Gain and uniform model error for the alternating adjacent-plane statistic."""
    _, b, yz = kernels(radius)
    mixed = [Q(t - MIX * s, SCALE) for s, t in zip(b.coeff, yz.coeff, strict=True)]
    err = sum(map(abs, mixed[2:])) + yz.error(0) + MIX * b.error(0)
    # Both the positive and negative parity sums are <= half the total spin mass.
    return mixed[1], err / (2 * mixed[1])


def lag_one(moments, factor):
    """From the last six directions. Factor converts lattice units to moment units."""
    if factor <= 0:
        raise ValueError("use a positive moment scale")
    a, b, c, d, e, f = moments
    weighted = Q(3, 7) * (a - b) + (Q(27, 28) - MIX) * body([c, d, e, f])
    gain, _ = lag_one_certificate()
    return weighted / (gain * factor)


def registry(n, phase=0, *, yz=False, radius=RADIUS):
    """Periodic n+n slab result. Multiply by layer_nmr.scale() to get kHz²."""
    if not isinstance(n, int) or n < 1 or not isinstance(phase, int):
        raise ValueError("need a positive integer slab width and integer plane offset")
    if n % 2:
        return Ball(Q(0), Q(0))
    k = kernels(radius)[2 if yz else 1]
    v = sum(c * (-1 if (j // n + phase) % 2 else 1) for j, c in enumerate(k.coeff))
    return Ball(Q(2 * v, n * SCALE), 2 * k.error(0) / n)


def film_registry(slabs, phase=0, *, yz=False, radius=RADIUS):
    """First *stack* plane at phase. Multiply by the undiluted dipolar unit."""
    if not isinstance(phase, int):
        raise TypeError("need integer plane offset")
    slabs = [(n, Q(p)) for n, p in slabs]
    k = kernels(radius)[2 if yz else 1]
    denominator = lcm(*(p.denominator for _, p in slabs))
    index, levels = [], [0]
    offset = mass = 0
    for n, p in slabs:
        if not isinstance(n, int) or n < 1 or not 0 <= p <= 1:
            raise ValueError("invalid slab")
        val = int(p * denominator)
        if levels[-1] != val:
            index.append(offset)
            levels.append(val)
        mass += n * val
        offset += n
    if not mass:
        raise ValueError("no heavy spins")
    if levels[-1]:
        index.append(offset)
        levels.append(0)
    v = tv = 0
    for a, i in enumerate(index):
        jump = levels[a + 1] - levels[a]
        tv += abs(jump)
        sign = -1 if (i + phase) % 2 else 1
        for j in range(1, radius + 1, 2):
            # Alternating correlation from differences of the two outer levels.
            diff = levels[bisect_right(index, i + j)] - levels[bisect_right(index, i - j - 1)]
            v += k.coeff[j] * sign * jump * diff
    return Ball(Q(v, 2 * SCALE * denominator * mass), Q(tv, 2 * mass) * k.error(0))


def strain_control(strain=Q("-0.00015"), radius=48):
    """Homogeneous fully occupied lattice, x spacing multiplied by 1+strain."""
    strain = Q(strain)
    u = (1 + strain) ** 2 - 1
    if abs(u) > Q("0.001") or 1 + strain <= 0:
        raise ValueError("outside the small-strain bound")
    p, q = u.numerator, u.denominator
    count = v = 0
    for x, _, _, t in vectors(radius):
        # alpha=x²/t. Subtract the unstrained contribution whose full sum is zero.
        s = x * x
        old = 3 * s - t
        a = q * t + p * s
        b = q**3 * (q * old + 2 * p * s)
        v += (512 * 6 * SCALE * (b * t**4 - old * a**4)) // (7 * a**4 * t**4)
        count += 1
    err = Kernel((0,) * (radius + 1), count).error(0) * Q(6 * 11, 7 * 4) * abs(u) + Q(
        count, SCALE
    )
    return Ball(Q(v, SCALE), err)


def quotient_error(k):
    """Bound the omitted tail in -symbol/sin², plus all floor errors."""
    r = k.radius
    d = Q(7, 2)
    if r <= d:
        raise ValueError("cutoff lies inside a covering cube")
    u = d / r
    # Mean of (|cos(theta)| + u)^4 in three dimensions.
    m4 = ((1 + u) ** 5 - u**5) / 5
    integral = Q(512 * 3, 7) * Q(11, 7) * (1 + u) ** 4 * (2 * m4 + Q(1, 20)) / (r - d)
    return integral + Q(k.terms * r * r, 2 * SCALE)


def bounds(k):
    """Uniform lower and upper bounds on -symbol/sin², including endpoint limits."""
    a = k.coeff
    # Terminate with an even lag, before the two outermost, sparsely sampled planes.
    last = 2 * (k.radius // 2 - 1)
    pivot = Q(a[last], SCALE)
    for j in range(last - 2, 0, -2):
        if pivot <= 0:
            raise ValueError("positive reverse pivots required")
        pivot = Q(a[j], SCALE) - Q(a[j + 1], 2 * SCALE) ** 2 / pivot
    if pivot <= 0:
        raise ValueError("positive final pivot required")
    # |U_{m-1}| <= m. The omitted even lag contributes at most j²/2,
    # an odd one (j²-1)/2, each times its absolute coefficient.
    envelope = [Q(abs(c) * (j * j - j % 2), 2 * SCALE) for j, c in enumerate(a)]
    err = quotient_error(k)
    return 2 * pivot - sum(envelope[last + 1 :]) - err, sum(envelope) + err


def check():
    k = kernel()
    low, high = bounds(k)
    print("sites", k.terms, "quotient error", float(quotient_error(k)))
    print("uniform bounds", float(low), float(high))
    assert low > Q("0.10") and high < 40
    factor = unit(3.567, 10.705) * 1e-6
    gain, residual = lag_one_certificate()
    assert residual < Q("0.0000195")
    print("adjacent-plane gain, error", float(gain), float(residual))
    for r, limit in zip(kernels(RADIUS)[1:], (Q("0.66"), Q("0.207")), strict=True):
        first = Q(r.coeff[1], SCALE)
        rest = Q(sum(map(abs, r.coeff[2:])), SCALE) + r.error(0)
        print("first odd lag", float(first), "higher-lag bound", float(rest))
        assert first > 63 and rest < limit

    def show(items, unit):
        return "  ".join(
            f"{float(b.value) * unit:+.9f} ± {float(b.error) * unit:.9f}" for b in items
        )

    print("strain example kHz²", show([strain_control()], factor))
    print("n, specimen, D₂, body contrast, Q_yz (kHz²)")
    for n in (1, 2, 3, 4, 5, 11, 12, 336, 1122):
        print(n, "periodic", show([k.stripe(n), registry(n), registry(n, yz=True)], scale()))
        if n >= 5:
            for mounted in (False, True):
                slabs = specimen(n, mounted)
                # Put the first film plane on A for both supported and free specimens.
                phase = -slabs[0][0] if mounted else 0
                v = k.film(slabs)
                assert v.value + v.error < 0
                out = [v, film_registry(slabs, phase), film_registry(slabs, phase, yz=True)]
                print(n, "mounted" if mounted else "free", show(out, factor))


if __name__ == "__main__":
    check()
