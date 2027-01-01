"""One directed NV orientation, first group plus two strong outer groups.

All fractions are population quantities unless stated otherwise. The proofs
and sampling assumptions are in docs/strong-shells.md.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import ceil, comb, cos, exp, log, log1p, pi

FIRST = tuple(sorted(set(permutations((0, 2, 2)))))
THREE = tuple(tuple(2 * x for x in u) for u in FIRST)
SIX = tuple(
    tuple(2 * x - y for x, y in zip(u, v, strict=True)) for u, v in permutations(FIRST, 2)
)
COUNTS = tuple(product(range(4), range(4), range(7)))
PERFECT = (0, 1)
HIDDEN = (1, 0, 1, 0, 0, 1)


def signs(counts):
    """Three 13C counts to sums of signs in groups of sizes 3, 3 and 6."""
    a, b, c = counts
    if a not in range(4) or b not in range(4) or c not in range(7):
        raise ValueError("use counts in [0,3], [0,3], [0,6]")
    return 2 * a - 3, 2 * b - 3, 2 * c - 6


def parts(counts):
    """Contributions to G and V. Only the average of V must be nonnegative."""
    a, b, c = signs(counts)
    return Q((a + b + c) ** 2, 4), Q(1 + 4 * a * a - b * b + 2 * a * c, 4)


def flags(counts):
    a, b, c = signs(counts)
    return abs(a) == 3, a + b + c != 0, bool(counts[2] % 2)


def score(counts, flip=0):
    """Contribution to an upper bound on theta. Optional iid label-flip correction."""
    eta = 1 - 2 * Q(flip)
    if not 0 < eta <= 1:
        raise ValueError("require 0 <= flip < 1/2")
    g, v = parts(counts)
    raw = Q(16, 15) * g + Q(8, 5) * v
    baseline = Q(36, 5)
    return baseline + (raw - baseline) / eta**2


def separate_bound(extreme, total, odd):
    """Valid even if the three flag probabilities come from separate panels."""
    return 34 * extreme + 30 * total + Q(8, 5) * odd


def layers(sequence):
    """Count laws in a periodic field with h(i,j,k) determined by i-j."""
    counts = Counter()
    bad = 0
    for n, h in enumerate(sequence):

        def at(offset, n=n):
            return sequence[(n + offset) % len(sequence)]

        steps = (1, -1, 0)
        a = sum(at(i) for i in steps)
        b = sum(at(2 * i) for i in steps)
        c = sum(at(2 * i - j) for i, j in permutations(steps, 2))
        counts[a, b, c] += 1
        bad += h + a != 2
    return {k: Q(v, len(sequence)) for k, v in counts.items()}, Q(bad, len(sequence))


def merged(law):
    out = Counter()
    for (a, b, c), p in law.items():
        out[a, b + c] += p
    return dict(out)


def flip_law(size, heavy, error):
    """Exact response of one count to independent symmetric site errors."""
    e = Q(error)
    if not 0 <= e < Q(1, 2) or not 0 <= heavy <= size:
        raise ValueError("invalid error or count")
    result = Counter()
    for lost in range(heavy + 1):
        for gained in range(size - heavy + 1):
            flips = lost + gained
            result[heavy - lost + gained] += (
                comb(heavy, lost)
                * comb(size - heavy, gained)
                * e**flips
                * (1 - e) ** (size - flips)
            )
    return result


def noisy_flag(counts, error):
    """Probability that one noisy observation raises any flag."""
    # The four unflagged triples satisfy K_first + K_three + K_six = 6.
    a, b, c = [flip_law(m, k, error) for m, k in zip((3, 3, 6), counts, strict=True)]
    return 1 - sum(a[i] * b[6 - i - j] * c[j] for i, j in product((1, 2), (2, 4)))


def zero_flag_cost(factor, target=0.01, alpha=0.05):
    """Independent noiseless visits needed to exclude theta >= target with zero hits."""
    return ceil(log(alpha) / log1p(-target / factor))


def harmonic(three=12.78, six=13.72):
    """Microsecond delay and worst-case even/odd separation for an isolated pair of groups."""
    delay = 15 / six
    mismatch = 3 * abs(three * delay - 14)
    if mismatch >= 0.5:
        raise ValueError("the 14:15 choice does not separate these couplings")
    return delay, cos(pi * mismatch)


def gaussian_response(delay, sigma):
    """Illustrative attenuation for a centred Gaussian of rms width sigma in MHz."""
    return exp(-2 * pi**2 * sigma**2 * delay**2)


def nitrogen_response(delay, spacing=2.158):
    """Fourier multiplier for three equally weighted copies spaced by spacing MHz."""
    return (1 + 2 * cos(2 * pi * spacing * delay)) / 3


def phase_bound(delay, origin=0.0, three_error=0.01, six_error=0.03):
    """Worst phase error in units of pi for the nominal 14:15 readout, errors in MHz."""
    mismatch = 3 * abs(12.78 * delay - 14) + 6 * abs(13.72 * delay - 15)
    return mismatch + delay * (3 * abs(three_error) + 6 * abs(six_error) + 2 * abs(origin))


def check():
    assert len(set(FIRST + THREE + SIX)) == 12
    original = []
    scores = []
    for counts in COUNTS:
        a, b, c = signs(counts)
        assert any(flags(counts)) == (abs(a) != 1 or abs(c) != 2 or a + b + c != 0)
        g, v = parts(counts)
        original.append(g + 2 * v)
        s = score(counts)
        scores.append(s)
        assert s <= 64 * any(flags(counts))
        assert s <= separate_bound(*flags(counts))
    assert (min(original), max(original)) == (-7, 68)
    assert (min(scores), max(scores)) == (Q(-16, 3), 64)
    print("Scores", min(scores), max(scores))
    ordered, t0 = layers(PERFECT)
    alternative, t1 = layers(HIDDEN)
    assert t0 == 0 and t1 == Q(2, 3) and merged(ordered) == merged(alternative)
    for law, theta in ((ordered, t0), (alternative, t1)):
        assert sum(p * parts(k)[1] for k, p in law.items()) == theta
        assert sum(p * flags(k)[2] for k, p in law.items()) == theta
        print("Theta", theta, "joint counts", law)
    print("Shared merged counts", merged(ordered))
    print("Zero-hit costs for 1% at 95%", zero_flag_cost(64), zero_flag_cost(1))
    print("Separate panel costs", *[ceil(float(c) * log(20) / 0.01) for c in (34, 30, Q(8, 5))])
    delay, margin = harmonic()
    print("Outer groups only, delay (us)", delay, "margin", margin)
    assert margin > 0.966
    for sigma in (0.2, 0.5):
        print("Gaussian width (MHz)", sigma, "attenuation", gaussian_response(delay, sigma))
    triplet = nitrogen_response(delay)
    limit = (1 / 3 - phase_bound(delay)) / (2 * delay)
    assert -0.08946 < triplet < -0.08944 and 9.44 < limit * 1000 < 9.45
    print("Equal-area 14N multiplier", triplet, "half-cycle origin shift (MHz)", 0.5 / delay)
    print("Sufficient origin tolerance with illustrative site bounds (kHz)", 1000 * limit)
    for e in [Q("0.001"), Q("0.01")]:
        valid = [noisy_flag(k, e) for k in COUNTS if not any(flags(k))]
        print("Site flip rate", float(e), "perfect flags", float(min(valid)), float(max(valid)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
