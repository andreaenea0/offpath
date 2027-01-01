"""What can an inner-shell count histogram predict about six other sites?

Unden et al. (2018), Table 1, sample A. No outer-shell counts are used.
See docs/unden.md for sampling assumptions and the meaning of the gain bounds.
"""

import csv
from fractions import Fraction as F
from math import comb, log, prod, sqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data/carbon/unden.csv"
ROUND = F(1, 2000)  # half the reported 0.1 percentage point


def sample():
    with DATA.open(newline="") as stream:
        (row,) = csv.DictReader(stream)
    assert row["sample"] == "A" and row["table"] == "1"
    q = tuple(F(row[f"k{k}_percent"]) / 100 for k in range(4))
    assert min(q) > 0 and sum(q) == 1
    return q, int(row["n_lower"])


def independent_bound(q):
    """AM-GM lower bound on sector sensitivity ratio for three fixed Bernoulli sites."""
    a, b, c, d = q
    return max(
        1.0,
        3 * float(a * a * d) ** (1 / 3) / float(b),
        3 * float(a * d * d) ** (1 / 3) / float(c),
    )


def binomial(n, p):
    return np.array([comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(n + 1)])


def homogeneous(q):
    """Match both extreme sectors at the same gain. Optimal for the archived row."""
    odds = float(q[3] / q[0]) ** (1 / 3)
    p = odds / (1 + odds)
    weights = np.array(q, float) / binomial(3, p)
    return p, weights / weights.min()


def moments(q):
    """Inclusion probabilities for one, two and three specified sites."""
    return ((q[1] + 2 * q[2] + 3 * q[3]) / 3, q[2] / 3 + q[3], q[3])


def contrast(q, fourth):
    """Outer conditional mean at K=3 minus that at K=0."""
    a, b, c = moments(q)
    return 6 * (fourth / q[3] - (a - 3 * b + 3 * c - fourth) / q[0])


def local_mixtures(q):
    """Two endpoint quadratures for a common latent Bernoulli probability."""
    a, b, c = moments(q)
    s = (c - a * b) / (b - a * a)
    r = (a * c - b * b) / (b - a * a)
    gap = sqrt(s * s - 4 * r)
    low = (float(s) - gap) / 2
    high = low + gap
    weight = (float(a) - low) / gap
    # Lower fourth moment by squaring p²-sp+r. Upper via p(1-p)(p-z)².
    z = (b - c) / (a - b)
    centre = (a - b) / (z * (1 - z))
    top = a - z * centre
    return [
        (s * c - r * b, ((low, 1 - weight), (high, weight))),
        (c - (b - c) * z, ((0, 1 - centre - top), (z, centre), (1, top))),
    ]


def finite_mixtures(q):
    """Exact endpoint laws on totals T in 0..9, using only exchangeability."""
    a, b, c = moments(q)
    # E[choose(T,j)] for j=0..3. For any cubic f, take its expectation
    # from Newton's expansion at zero in the binomial polynomial basis.
    means = (1, 9 * a, 36 * b, 84 * c)

    def expectation(poly):
        return sum(
            m * sum((-1) ** (j - i) * comb(j, i) * poly(i) for i in range(j + 1))
            for j, m in enumerate(means)
        )

    for support, sign in [((0, 1, 6, 7), 1), ((0, 3, 4, 9), -1)]:
        # The quartic minus its cubic interpolant has this sign on every integer.
        assert all(sign * prod(t - i for i in support) >= 0 for t in range(10))
        weights = {}
        for i in support:

            def basis(t, node=i, nodes=support):
                return prod(F(t - j, node - j) for j in nodes if j != node)

            weights[i] = expectation(basis)
        assert min(weights.values()) > 0 and sum(weights.values()) == 1
        for k in range(4):
            observed = sum(
                w * F(comb(t, k) * comb(9 - t, 3 - k), 84) for t, w in weights.items()
            )
            assert observed == q[k]
        yield sum(w * F(comb(t, 4), 126) for t, w in weights.items()), weights


def kl_end(x, upper, level):
    """Outward endpoint of {theta : D(x || theta) <= level}, in floating point."""
    if not 0 < x < 1:
        raise ValueError("the archived categories must lie inside (0, 1)")
    left, right = x, float(upper)
    for _ in range(60):
        y = (left + right) / 2
        if y in (left, right):
            break
        if x * log(x / y) + (1 - x) * log((1 - x) / (1 - y)) < level:
            left = y
        else:
            right = y
    return right


def adverse(q, n=None, alpha=0.05):
    """Outward rounding and optional four one-sided confidence bounds.

    The output is a collection of coordinate bounds, not a histogram.
    """
    rounded = [float(x + sign * ROUND) for x, sign in zip(q, (-1, 1, 1, -1), strict=True)]
    if n is None:
        return rounded
    if n <= 0 or not 0 < alpha < 1:
        raise ValueError("invalid sample size or error probability")
    return [kl_end(x, i in (1, 2), log(4 / alpha) / n) for i, x in enumerate(rounded)]


def prediction_floor(bounds, ratio):
    """Lower bounds on the outer count difference allowing K-only selection."""
    if ratio < 1:
        raise ValueError("the maximum-to-minimum gain ratio must be at least one")
    a, b, c, d = map(float, bounds)
    heavy = 3 * d / (3 * d + ratio * c)
    light = 3 * a / (3 * a + ratio * b)

    def after_third(x):
        return max(2 * j - j * (j + 1) / (7 * x) for j in range(7))

    return after_third(heavy) + after_third(light) - 6, 6 * (heavy + light - 1)


def calibrate(q, conditional_counts):
    """Invert selection from the outer conditional means under exchangeability."""
    y = np.asarray(conditional_counts, float) / 6
    q = np.asarray(q, float)
    if y.shape != (4,) or not np.all((0 < y) & (y < 1)):
        raise ValueError("four strictly interior conditional means required")
    if q.shape != (4,) or not np.all(q > 0) or not np.isclose(q.sum(), 1):
        raise ValueError("four positive sector frequencies summing to one required")
    ratios = np.array([3, 1, 1 / 3]) * y[:-1] / (1 - y[1:])
    sectors = np.r_[1, np.cumprod(ratios)]
    sectors /= sectors.sum()
    gains = q / sectors
    return sectors, gains / gains.min()


def check():
    q, n = sample()
    p, weights = homogeneous(q)
    assert abs(max(weights) - independent_bound(q)) < 1e-12
    print(f"Homogeneous p={p:.9f}, gains {weights}, lower bound {independent_bound(q):.8f}")
    for fourth, law in finite_mixtures(q):
        print(
            f"Nine-site law {law}, fourth={fourth}, contrast={float(contrast(q, fourth)):.8f}"
        )
    for fourth, law in local_mixtures(q):
        joint = sum(
            float(w) * np.outer(binomial(3, float(t)), binomial(6, float(t))) for t, w in law
        )
        assert joint.min() >= 0
        np.testing.assert_allclose(joint.sum(axis=1), np.array(q, float), rtol=0, atol=2e-15)
        counts = joint @ np.arange(7) / joint.sum(axis=1)
        assert abs(counts[3] - counts[0] - float(contrast(q, fourth))) < 1e-12
        print(
            f"Local mixture {law}, outer means {counts}, contrast={counts[3] - counts[0]:.8f}"
        )
    for label, bounds in [("rounding", adverse(q)), ("95%", adverse(q, n))]:
        print(f"{label} selection floor {independent_bound(bounds):.8f}")
        for ratio in (1, 1.7, 2):
            finite, latent = prediction_floor(bounds, ratio)
            print(
                f"R={ratio}, outer difference at least {finite:.6f} (finite), {latent:.6f} (latent)"
            )


if __name__ == "__main__":
    check()
