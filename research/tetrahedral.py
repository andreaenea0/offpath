"""Certify a four-order sign threshold under tetrahedral site symmetry."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

DATA = Path(__file__).resolve().parents[1] / "data/carbon"
ORDERS = (1, 3, 4, 5)
DIVISIONS = 4096
SCALE = 10**11

# Rational coefficients selected by an exploratory dual moment fit.
# d, -q_A, -q_B, four cosine and four sine multipliers, all times 10^15.
DUAL = (
    9397933681687844,
    -4942447317908024,
    -5285876353957733,
    -8176056992754903,
    -693018535279398,
    325643131024383,
    -26934901296469,
    10427554772785408,
    -415584195912108,
    -115732638672392,
    64951985125282,
)


def pair_minimum(values):
    """Minimum sum over all four indices with zero sum on a centred integer grid."""
    m = len(values)
    assert m % 2 == 1 and values.dtype == np.int64
    assert values.min() > -(2**60) and values.max() < 2**60
    # j >= i suffices. All 2m-1 indices are covered, no sentinel survives.
    pairs = np.full(2 * m - 1, np.iinfo(np.int64).max)
    for i, value in enumerate(values):
        window = pairs[2 * i : i + m]
        np.minimum(window, value + values[i:], out=window)
    assert pairs.max() < 2**61
    return int(np.min(pairs + pairs[::-1]))


def residual_bound(side, dual, norms):
    """Lower bound on the mean dual residual over every zero-sum quartet."""
    q = -dual[1 + side]
    constant = (-1) ** side - dual[0]
    assert q > 0 and constant + q * 25 / 4 - sum(norms) > 1  # one |x_j| > 5
    waves = list(zip(ORDERS, dual[3:7], dual[7:], strict=True))
    third = sum(n**3 * norm for n, norm in zip(ORDERS, norms, strict=True))
    h = arb(1) / DIVISIONS

    def floor_chord(i):
        x = i * h
        value = constant + q * x * x
        curvature = 2 * q
        for n, a, b in waves:
            sine, cosine = (n * (x - side * arb.pi() / 2)).sin_cos()
            term = a * cosine + b * sine
            value -= term
            curvature += n * n * term
        # Both endpoints pay for the full adjacent interpolation error.
        upper = max(arb(0), (curvature + h * third).upper())
        adjusted = value - upper * h * h / 8
        return int((adjusted * SCALE).lower().floor().fmpz())

    end = 5 * DIVISIONS
    table = np.fromiter((floor_chord(i) for i in range(-end, end + 1)), dtype=np.int64)
    return min(arb(1), arb(pair_minimum(table)) / (4 * SCALE))


def mirror(signal):
    """Apply (-i)^n times conjugation in the order (1, 3, 4, 5)."""
    x1, x3, x4, x5, y1, y3, y4, y5 = signal
    return [-y1, y3, x4, -y5, -x1, x3, -y4, -x5]


def bounds(variances, signal, gain, dual, norms, residuals, max_count):
    # The table at zero variance can be shifted by the exact constant -q_s v_s.
    left, right = [residuals[i] + dual[1 + i] * v for i, v in enumerate(variances)]
    score = dual[0] + sum(t * u for t, u in zip(dual[3:], signal, strict=True))
    # m_A=(1+b)/2 and m_B=(1-b)/2. Keep the two residuals separate.
    factor = 1 - (left - right) / 2
    assert factor > 0
    intercept = score + (left + right) / 2
    eta = intercept / (factor * gain)
    radius = (intercept - factor * gain * max_count / 256) / sum(norms)
    return 256 * eta, radius


def check_bounds(name, variances, signal, gain, dual, norms, residuals):
    lower, radius = bounds(variances, signal, gain, dual, norms, residuals, 0)
    negative_upper, increase = bounds(
        variances[::-1], mirror(signal), gain, dual, norms, residuals, -2
    )
    print(name, "bounds on 256*eta", lower, -negative_upper)
    if name == "gp8":
        print(name, "lower bounds on 4096*eta and distance", lower * 16, radius)
        assert lower * 16 > arb("0.385") and -negative_upper < arb("1.98")
        print(name, "lower bound on distance to 256*eta >= 2", increase)
        assert radius > arb("2.60e-7") and increase > arb("2.60e-7")
    else:
        assert lower > arb("-0.09") and -negative_upper < arb("2.09")


def verify_fit(name, case, supports, variances, signal, gain, dual, norms):
    """A nonsingular system and strictly positive orbit weights certify existence."""
    multiplier, sigma = {
        "odd": ("-16", "0.02"),
        "midpoint": ("-16", "0.01"),
        "negative": ("-1", "0.01"),
        "zero": ("0", "0.01"),
        "one": ("16", "0.01"),
        "double": ("32", "0.01"),
        "upper": ("0.39", "0.0002"),
        "radius": ("0", "0.0002"),
    }[case]
    orders = (1, 3, 5) if case == "odd" else ORDERS
    variance = arb(sigma) ** 2
    mass = (1 + gain * arb(multiplier) / 4096) / 2
    rhs = [mass, 1 - mass, mass * variances[0], (1 - mass) * variances[1]]
    shifts = [arb(0)] * 8
    if case == "midpoint":
        shifts = [arb("1.15e-6") * v for v in (9, 14, -11, 0, -11, 4, 9, -14)]
        assert all(
            shifts[j] ** 2 + shifts[j + 4] ** 2 < (2 * arb("8.4e-6")) ** 2 for j in range(4)
        )
    if case == "radius":
        # Each pair is an exact unit vector times the same radius.
        shifts = [-arb("2.62e-7") * u / v for u, v in zip(dual[3:], norms * 2, strict=True)]
    rhs.extend(f + d for f, d, n in zip(signal, shifts, ORDERS * 2, strict=True) if n in orders)

    columns = []
    for side, points in supports:
        assert len(points) == 4 and sum(points) == 0
        x = [arb(t) / 1000 for t in points]
        column = [arb(0)] * 4
        column[side] = arb(1)
        column[side + 2] = variance + sum(t * t for t in x) / 4
        for wave in (arb.cos, arb.sin):
            for n in orders:
                theta = [n * (t - side * arb.pi() / 2) for t in x]
                column.append((-variance * n * n / 2).exp() * sum(map(wave, theta)) / 4)
        columns.append(column)

    assert len(columns) == len(rhs)
    inverse = arb_mat(columns).transpose().inv()
    weights = inverse * arb_mat(len(rhs), 1, rhs)
    assert all(weights[j, 0] > arb("0.00002") for j in range(len(rhs)))
    print(
        name,
        case,
        "minimum joint weight at least",
        min(int((weights[j, 0] * 10**8).lower().floor().fmpz()) for j in range(len(rhs)))
        / 10**8,
    )


def main():
    heavy = arb("13.00335483507")
    gain = (heavy - 12) / (heavy + 12)
    dual = [arb(c) / 10**15 for c in DUAL]
    norms = [(a * a + b * b).sqrt() for a, b in zip(dual[3:7], dual[7:], strict=True)]
    residuals = [residual_bound(i, dual, norms) for i in (0, 1)]
    supports = defaultdict(list)
    with (DATA / "tetrahedral.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            side = {"A": 0, "B": 1}[row["sublattice"]]
            points = [int(row[f"x{j}_mrad"]) for j in range(1, 5)]
            supports[row["model"], row["case"]].append((side, points))
    with (DATA / "two-orders.csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["temperature_K"] == "1200"]
        rows = [r for r in rows if r["sites"] == "1024"]
        assert sorted(r["model"] for r in rows) == ["gp8", "mp-66"]
    for name in ("gp8", "mp-66"):
        (row,) = (r for r in rows if r["model"] == name)
        variances = [arb(row["var_" + side], "1e-11") for side in "AB"]
        signal = [
            arb("0" if (part, n) == ("im", 4) else row[part + str(n)], "1e-11")
            for part in ("re", "im")
            for n in ORDERS
        ]
        check_bounds(name, variances, signal, gain, dual, norms, residuals)
        cases = ["odd", "midpoint"]
        if name == "gp8":
            cases.extend(("upper", "radius", "one"))
        else:
            cases.extend(("zero", "negative", "double"))
        for case in cases:
            verify_fit(
                name, case, supports.pop((name, case)), variances, signal, gain, dual, norms
            )
    assert not supports


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    with ctx.workprec(160):
        main()
