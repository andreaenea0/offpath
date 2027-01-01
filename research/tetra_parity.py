"""Three-wise independent diamond isotope fields with prescribed violations.

Exact rational probabilities and finite patch sampling. See docs/tetra-parity.md.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod

TETRA = ((0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0))
THIRD = tuple(
    r
    for r in product(range(-2, 5, 2), repeat=3)
    if sum(r) % 4 == 0 and sum((x - 1) ** 2 for x in r) == 11
)


def flipped(site):
    """The distinguished residue class on each sublattice."""
    x, y, z = site
    return x % 4 == y % 4 == z % 4


def mark(sites, parity, bits):
    """One labelled copy, bits[(axis, coordinate)] in {0, 1}."""
    return tuple(
        (-1) ** (bits[0, x] ^ bits[1, y] ^ bits[2, z]) * (parity if flipped((x, y, z)) else 1)
        for x, y, z in sites
    )


def common(sites, width):
    """Probability that four centred cubes select the same priority winner."""

    def volume(points):
        return prod(max(0, width - max(xs) + min(xs)) for xs in zip(*points, strict=True))

    union = sum(
        (-1) ** (len(group) + 1) * volume(group)
        for count in range(1, 5)
        for group in combinations(sites, count)
    )
    return Q(volume(sites), union)


@dataclass(frozen=True)
class Plan:
    width: int
    positive: Q

    @property
    def parity(self):
        return (2 * self.positive - 1) * common(TETRA, self.width)

    @property
    def violation(self):
        return (5 - 3 * self.parity) / 8


def design(theta, width=None):
    """Choose one finite range, or use a specified common width for comparisons."""
    theta = Q(theta)
    if not Q(1, 4) < theta < 1:
        raise ValueError("finite dependence requires 1/4 < theta < 1")
    target = (5 - 8 * theta) / 3
    if width is None:
        width = 7
        while common(TETRA, width) < abs(target):
            width = 2 * width + 1
    if not isinstance(width, int) or width < 7 or width % 2 == 0:
        raise ValueError("choose an odd integer width of at least 7 for the shell comparison")
    positive = (1 + target / common(TETRA, width)) / 2
    if not 0 <= positive <= 1:
        raise ValueError("the chosen width cannot reach this violation fraction")
    return Plan(width, positive)


def sample(sites, plan, rng):
    """Draw one finite marginal without storing a cube of priorities.

    Reveal the largest priority in the union of the remaining cubes. Its
    location is uniform. Proposing one random cube and a point in it counts
    locations once per covering cube, so accept with reciprocal multiplicity.
    The unused priorities retain a uniform relative order. Supply random.Random
    or a compatible generator. Call once for the full set of desired sites.
    """
    sites = tuple(sites)
    for x, y, z in sites:
        if not (x % 2 == y % 2 == z % 2 and (x + y + z) % 4 == 3 * (x % 2)):
            raise ValueError("sites must lie on diamond in quarter-cell units")
    active = list(range(len(sites)))
    result = [None] * len(sites)
    half = plan.width // 2
    while active:
        point = sites[rng.choice(active)]
        center = tuple(x + rng.randrange(-half, half + 1) for x in point)
        covered = [
            i
            for i in active
            if all(abs(a - b) <= half for a, b in zip(sites[i], center, strict=True))
        ]
        if rng.randrange(len(covered)):
            continue
        p = plan.positive
        parity = 1 if rng.randrange(p.denominator) < p.numerator else -1
        patch = [sites[i] for i in covered]
        bits = dict.fromkeys((j, x) for site in patch for j, x in enumerate(site))
        values = mark(patch, parity, {key: rng.getrandbits(1) for key in bits})
        for i, v in zip(covered, values, strict=True):
            result[i] = v
        active = [i for i in active if result[i] is None]
    return tuple(result)


def fourth(sites, plan):
    """Expected product on four distinct sites, including all interfaces."""
    if len(sites) != 4 or len(set(sites)) != 4:
        raise ValueError("expected four distinct sites")
    for coordinates in zip(*sites, strict=True):
        if any(coordinates.count(x) % 2 for x in coordinates):
            return Q(0)
    factor = 2 * plan.positive - 1 if sum(map(flipped, sites)) % 2 else Q(1)
    return factor * common(sites, plan.width)


def shell_statistic(heavy):
    """Fourth elementary symmetric polynomial of twelve signs from one count."""
    if not 0 <= heavy <= 12:
        raise ValueError("expected a count between 0 and 12")
    return sum((-1) ** j * comb(12 - heavy, j) * comb(heavy, 4 - j) for j in range(5))


def shell_mean(plan):
    return sum(fourth(group, plan) for group in combinations(THIRD, 4))


def check():
    assert len(THIRD) == 12
    assert common(TETRA, 13) == Q(1331, 3343)
    for theta in [Q(1, 2), Q(5, 8), Q(3, 4)]:
        plan = design(theta, 13)
        assert plan.violation == theta
        assert fourth(TETRA, plan) == plan.parity
        score = shell_mean(plan)
        assert score == (5 - 8 * theta) * Q(847, 4179) / Q(1331, 3343)
        print(f"theta={theta}, P(positive)={plan.positive}, E[shell statistic]={score}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
