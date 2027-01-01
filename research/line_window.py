"""Positive line-shape tests with arbitrary common convolution and exact clipping."""

import argparse
import csv
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np
from joint_harmonics import construct
from nv_parity import carrier, lines
from odmr import CARRIER, OPTIONS, A, read, subtract, traces

DATA = Path(__file__).resolve().parents[1] / "data/carbon/window.csv"
FIELDS = (
    "figure",
    "p",
    "strip_pct",
    "baseline",
    "lo",
    "hi",
    "peak",
    "fraction",
    "abs_half",
    "abs_quarter",
    "wings",
    "negative_fraction",
)
TIMES = np.array([0.5, 0.25]) / A
SCALE = 1.7


def area(x, y, lo, hi):
    if not x[0] <= lo < hi <= x[-1]:
        raise ValueError("band outside scan")
    z = np.r_[lo, x[(x > lo) & (x < hi)], hi]
    h = np.interp(z, x, y)
    return np.dot(np.diff(z), h[1:] + h[:-1]) / 2


def features(x, y):
    """Integrate both frequencies by Gauss quadrature on each affine PDF segment."""
    nodes, weights = np.polynomial.legendre.leggauss(12)
    dx = np.diff(x)[:, None]
    nu = x[:-1, None] + dx * (nodes + 1) / 2
    mass = dx * weights * np.interp(nu, x, y) / 2
    return abs(np.exp(2j * np.pi * np.outer(TIMES, nu)) @ mass.ravel() / mass.sum())


def extract(path):
    for fig, p, xx, y in traces(path):
        if p not in (0.25, 0.5):
            continue
        x = xx - CARRIER
        keep = abs(x) <= 40
        peak = x[keep][np.argmax(y[keep])]
        for width, method in OPTIONS:
            h = subtract(x, y, width, method)
            band = area(x, h, peak - A / 6, peak + A / 6)
            total = area(x, h, x[0], x[-1])
            # Additional wing and baseline diagnostics were chosen after the primary test.
            wings = area(x, h, x[0], peak - 3 * A / 4) + area(x, h, peak + 3 * A / 4, x[-1])
            changes = h[1:] * h[:-1] < 0
            crossings = (
                x[:-1][changes] - np.diff(x)[changes] * h[:-1][changes] / np.diff(h)[changes]
            )
            grid = np.sort(np.r_[x, crossings])
            negative = -area(grid, np.minimum(0, np.interp(grid, x, h)), x[0], x[-1])
            yield [
                fig,
                p,
                width,
                method,
                x[0],
                x[-1],
                peak,
                band / total,
                *features(x, h),
                wings / total,
                negative / total,
            ]


def weights(p, ratio, mean_only=False):
    """All candidates for scalar extremization of normalized mixtures."""
    if not 0 < p < 1 or ratio < 1 or not np.isfinite(ratio):
        raise ValueError("requires p in (0,1) and a finite ratio >= 1")
    if mean_only:
        laws = []
        for i, j in combinations(range(4), 2):
            if i <= 3 * p <= j:
                law = np.zeros(4)
                law[i], law[j] = (j - 3 * p) / (j - i), (3 * p - i) / (j - i)
                laws.append(law)
    else:
        laws = [[comb(3, k) * p**k * (1 - p) ** (3 - k) for k in range(4)]]
    gains = np.array(list(product([1, ratio] if ratio > 1 else [1], repeat=4)))
    candidates = (np.array(laws)[:, None, :] * gains).reshape(-1, 4)
    return candidates / candidates.sum(axis=1, keepdims=True)


def sticks(tensor, field):
    freqs = []
    mass = []
    for k in range(4):
        f, w = np.array(lines(k, tensor, field)).T
        freqs.extend(f - carrier(field))
        mass.extend(np.outer(w, np.eye(4)[k]))
    return np.array(freqs), np.array(mass)


def old_prediction(row, field):
    f, w = sticks(1, field)
    m = w @ np.array([SCALE, 3, 3 * SCALE, 1]) / (4 * (1 + SCALE))
    centers, props = construct(row, field)
    omega = 2 * np.pi * TIMES
    factor = np.exp(-0.5 * (4 * omega) ** 2) * (np.exp(1j * np.outer(omega, centers)) @ props)
    return abs(factor * (np.exp(1j * np.outer(omega, f)) @ m))


def event_table(f, w, edges):
    """Mass in each half-open interval for every distinct shift pattern.

    Each pattern is represented by an interior point between two successive
    events. At an event, half-open bins reproduce the pattern on the right.
    """
    boundaries = np.unique((np.asarray(edges)[:, None] - f).ravel())
    # Compare against edge - f directly to avoid near-coincident midpoint rounding.
    mask = boundaries[:-1, None, None] >= (np.asarray(edges)[None, :, None] - f)
    return (mask[:, :-1] & ~mask[:, 1:]) @ w


def ceiling(table, candidates):
    detected = table @ candidates.T
    total = detected.sum(axis=1)
    return np.max(np.divide(detected[:, 1], total, out=np.zeros_like(total), where=total > 0))


def simple(row, field):
    _, p, _, _, lo, hi, peak, *_ = row
    f, w = sticks(1, field)
    prior = weights(p, SCALE)
    caps = abs(np.exp(2j * np.pi * np.outer(TIMES, f)) @ w @ prior.T).max(axis=1)
    edges = [lo, peak - A / 6, peak + A / 6, hi]
    ceilings = []
    for tensor in range(1, 5):
        table = event_table(*sticks(tensor, field), edges)
        ceilings.append(
            [ceiling(table, q) for q in (prior, weights(p, 1, True), weights(p, SCALE, True))]
        )
    return caps, np.array(ceilings)


def load():
    with DATA.open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == list(FIELDS)
        for fig, p, width, method in [row[:4] for row in read() if row[1] in (0.25, 0.5)]:
            row = next(rows)
            assert row[:4] == list(map(str, [fig, p, width, method]))
            assert len(row) == len(FIELDS)
            yield [fig, p, width, method, *map(float, row[4:])]
        assert next(rows, None) is None


def replay():
    originals = {tuple(r[:4]): r for r in read()}
    rows = list(load())
    for fig, p in product([2, 3], [0.25, 0.5]):
        group = [r for r in rows if r[:2] == [fig, p]]
        values = np.array([r[7:] for r in group])
        print(f"Fig {fig} p={p} band / half / quarter / wings / negative mass:")
        print("  min", values.min(axis=0), "max", values.max(axis=0))
        for field in [0.472] if fig == 2 else [0.4721, 0.473]:
            caps, limits = simple(group[0], field)
            print(f"{field} T: Fourier limits", caps)
            print(
                "  band ceilings (binomial, mean only, mean and gains)",
                limits[0],
                "maxima over tensors",
                limits.max(axis=0),
            )
            assert np.all(values[:, 0] < limits[0, 1:].min())
            if p == 0.5:
                frozen = np.array(
                    [old_prediction(originals[tuple(r[:4])], field) for r in group]
                )
                print("  matched harmonics model predictions", frozen)
                assert np.all(frozen < caps) and np.all(values[:, 1:3] > caps)
                assert limits[:, 0].max() < 0.4 < values[:, 0].min()
            else:
                assert np.all(values[:, 1:3] < caps)
                assert values[:, 0].max() < limits[:, 0].min()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pdf", type=Path, help="verify the summaries from the pinned source PDF"
    )
    parser.add_argument("--export", type=Path, help="write summaries extracted from --pdf")
    args = parser.parse_args()
    if args.export:
        if not args.pdf:
            parser.error("--export requires --pdf")
        with args.export.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(FIELDS)
            for row in extract(args.pdf):
                writer.writerow(row[:4] + [f"{v:.9f}" for v in row[4:]])
    else:
        if args.pdf:
            for obs, ref in zip(extract(args.pdf), load(), strict=True):
                assert obs[:4] == ref[:4]
                np.testing.assert_allclose(obs[4:7], ref[4:7], rtol=0, atol=0.005)
                np.testing.assert_allclose(obs[7:], ref[7:], rtol=0, atol=2e-6)
        replay()
