"""Sign of the axial 13C second-moment difference in [100] diamond layers.

All sign decisions use integer or rational enclosures. Only SI conversion
and plotting use floating point. See docs/layer-nmr.md.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

from dipolar import Ball, unit
from pair_nmr import TRIG_SCALE, cosine_table

SCALE = 10**18
RADIUS = 128
GRID = 2048  # intervals on [0, pi]
LOW, HIGH = 640, 704  # rising branch, in units pi/GRID
END = 14  # endpoint neighbourhood, same units


def distance(j, n):
    """Distance (in planes) to the closest multiple of the period 2n."""
    return n - abs(j % (2 * n) - n)


@dataclass(frozen=True)
class Kernel:
    coeff: tuple[int, ...]
    terms: int

    @property
    def radius(self):
        return len(self.coeff) - 1

    def error(self, power):
        """Absolute tail plus fixed-point error for up to two derivatives."""
        if power not in (0, 1, 2):
            raise ValueError("use derivative order 0, 1 or 2")
        r, d = self.radius, Q(7, 5)
        bound = 4096 * (1 + d / r) ** (6 - power) / (d**3 * (r - d) ** (3 - power))
        # Two disjoint-ball sums, one per FCC lattice. Cubic symmetry of
        # the radial envelope saves a factor of three for x².
        if power != 2:
            bound *= Q(3, 3 - power)
        return bound + Q(self.terms * r**power, SCALE)

    def stripe(self, n):
        """Ideal square wave, infinitely many periods, n planes per isotope."""
        if not isinstance(n, int) or n < 1:
            raise ValueError("a slab needs a positive integer number of planes")
        if n == 1:  # exactly zero by the two separate cubic orbits
            return Ball(Q(0), Q(0))
        v = sum(a * distance(j, n) for j, a in enumerate(self.coeff))
        return Ball(Q(-2 * v, n * SCALE), 2 * min(self.error(0), self.error(1) / n))

    def thick_margin(self):
        """Lower bound on the weighted distance, simultaneously for n >= 4."""
        v = sum(j * (a if j <= 4 else min(0, a)) for j, a in enumerate(self.coeff))
        return Q(v, SCALE) - self.error(1)

    def profile(self, concentrations):
        """Axial difference in lattice units, including normalization per spin."""
        p = tuple(Q(t) for t in concentrations)
        if not p or min(p) < 0 or max(p) > 1 or sum(p) == 0:
            raise ValueError("need a physical profile with some heavy nuclei")
        mean = sum(p) / len(p)
        centred = [x - mean for x in p]
        corr = [
            sum(x * centred[(i + j) % len(p)] for i, x in enumerate(centred)) / sum(p)
            for j in range(min(len(p), len(self.coeff)))
        ]
        v = sum(a * corr[j % len(p)] for j, a in enumerate(self.coeff)) / SCALE
        return Ball(v, corr[0] * self.error(0))

    def film(self, slabs):
        """Open [100] stack. Each (thickness, heavy fraction) denotes one slab."""
        jumps = {}
        offset = 0
        prev = mass = power = Q(0)
        for thickness, p in slabs:
            p = Q(p)
            if not isinstance(thickness, int) or thickness < 1 or not 0 <= p <= 1:
                raise ValueError("invalid thickness or fraction")
            mass += p * thickness
            power += p * p * thickness
            if p != prev:
                jumps[offset] = p - prev
            offset += thickness
            prev = p
        if not mass:
            raise ValueError("no heavy spins")
        if prev:
            jumps[offset] = -prev

        # Differences over a lag j are sums over j consecutive jumps.
        # Correlate sparse interfaces without expanding a thick substrate.
        pairs = [Q(0)] * self.radius
        for index, jump in jumps.items():
            for j in range(self.radius):
                if index + j in jumps:
                    pairs[j] += jump * jumps[index + j]
        v = Q(0)
        slope = pairs[0]
        square = Q(0)
        for j in range(1, self.radius + 1):
            square += slope
            v -= self.coeff[j] * square
            if j < self.radius:
                slope += 2 * pairs[j]
        tv = sum(map(abs, jumps.values()))
        err = min(self.error(0) * power, self.error(1) * tv / 2) / mass
        return Ball(v / (2 * SCALE * mass), err)

    def blur_bounds(self):
        """Uniform bounds for the cusps of the square-wave autocorrelation."""
        a = self.coeff
        low = Q(a[0] - max(map(abs, a[4:8])) - sum(map(abs, a[8:])), SCALE) - self.error(0)
        high = Q(abs(a[1]) + sum(map(abs, a[3:])), SCALE) + self.error(0)
        return low, high

    def crossing(self):
        """Certify one interior sign change using C² endpoint and C¹ interior bounds."""
        h = Q(22, 7 * GRID)
        # At either endpoint the value and first derivative vanish exactly.
        # Bound curvature change at distance END*h by 1 - cos(j t).
        curv = [Q(-a * j * j, SCALE) for j, a in enumerate(self.coeff)]
        variation = sum(abs(c) * min(2, (j * END * h) ** 2 / 2) for j, c in enumerate(curv))
        err = variation + self.error(2)
        left = sum(curv) + err
        right = sum((-1) ** j * c for j, c in enumerate(curv)) - err
        assert left < 0 < right

        table, width = cosine_table(GRID // 2)
        table = table.tolist()

        def grid(i, order=0):
            return Q(
                sum(
                    (a if not order else -j * a)
                    * table[(j * i - order * (GRID // 2)) % (2 * GRID)]
                    for j, a in enumerate(self.coeff)
                ),
                SCALE * TRIG_SCALE,
            )

        def uncertainty(order):
            size = sum(abs(a) * j**order for j, a in enumerate(self.coeff))
            return self.error(order) + Q(size * int(width), SCALE * TRIG_SCALE)

        curvature = sum(map(abs, curv)) + self.error(2)
        value_err = uncertainty(0) + h * h * curvature / 8
        slope_err = uncertainty(1) + h * curvature / 2
        neg = max(grid(i) for i in range(END, LOW + 1)) + value_err
        pos = min(grid(i) for i in range(HIGH, GRID - END + 1)) - value_err
        slope = min(grid(i, 1) for i in range(LOW, HIGH + 1)) - slope_err
        assert neg < 0 < pos and slope > 0
        # Optional tighter bracket using the two nearest sign-certified samples.
        lo = max(i for i in range(LOW, HIGH + 1) if grid(i) < -uncertainty(0))
        hi = min(i for i in range(LOW, HIGH + 1) if grid(i) > uncertainty(0))
        return (lo, hi), (left, right, neg, pos, slope)


@lru_cache(None)
def kernel(radius=RADIUS):
    """Count all ordered displacements about an A origin in a Euclidean ball."""
    if radius < 3:
        raise ValueError("cutoff too small")
    coeff = [0] * (radius + 1)
    count = 0
    for x in range(-radius, radius + 1):
        for y in range(-radius + (radius + x) % 2, radius + 1, 2):
            left = radius**2 - x * x - y * y
            if left < 0:
                continue
            limit = isqrt(left)
            z0 = -limit + (limit + 3 * (x % 2) - x - y) % 4
            for z in range(z0, limit + 1, 4):
                t = x * x + y * y + z * z
                if t:
                    num = (t - 3 * x * x) ** 2 - (t - 3 * y * y) ** 2
                    coeff[abs(x)] += (512 * SCALE * num) // t**5
                    count += 1
    return Kernel(tuple(coeff), count)


def scale(lo=0.00001, hi=0.99):
    """Illustrative axial prefactor in kHz² for a two-concentration profile."""
    return unit(3.567, 10.705) * 1e-6 * (hi - lo) ** 2 / (2 * (hi + lo))


def specimen(n, substrate=False, heavy_first=True):
    """Integer approximations to 3 µm of film, optionally on 0.5 mm of diamond."""
    count = round(Q(30000 * 4 * 1000, 3567 * 2 * n))
    high, low = (n, Q("0.99")), (n, Q("0.00001"))
    layers = [high, low] if heavy_first else [low, high]
    mount = [(round(Q(5000000 * 4 * 1000, 3567)), Q("0.011"))] if substrate else []
    return mount + layers * count


def mixed(n, alpha=Q(1, 4)):
    """Two-concentration periodic slabs with symmetric nearest-plane mixing."""
    f = [Q("0.99")] * n + [Q("0.00001")] * n
    return [
        (1 - 2 * alpha) * p + alpha * (f[i - 1] + f[(i + 1) % len(f)]) for i, p in enumerate(f)
    ]


def check():
    k = kernel()
    print("sites", k.terms, "errors", [float(k.error(i)) for i in range(3)])
    bracket, margins = k.crossing()
    print("Crossing in units pi/", GRID, bracket, "bounds", *map(float, margins))
    print("Thickness-independent lower bound from n=4", float(k.thick_margin()))
    assert k.thick_margin() > 0
    low, high = k.blur_bounds()
    assert low > Q("1.22") and high < Q("6.24")
    hz = unit(3.567, 10.705) * 1e-6
    for n in (5, 11, 12, 336, 1122):
        print(f"{n} planes, mixed periodic, unsupported, on substrate (kHz²)")
        for v in (k.profile(mixed(n)), k.film(specimen(n)), k.film(specimen(n, True))):
            print(f"{float(v.value) * hz:.8f} ± {float(v.error) * hz:.8f}")
    for n in (1, 2, 3, 4, 5, 6, 11, 12, 336, 1122):
        v = k.stripe(n)
        if n > 1:
            sign = 1 if n < 4 else -1
            assert sign * v.value > v.error
        print(
            f"{n:4}  {v}   {float(v.value) * scale():+.8f} ± {float(v.error) * scale():.8f} kHz²"
        )


if __name__ == "__main__":
    check()
