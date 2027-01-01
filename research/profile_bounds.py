"""Post hoc finite-window witnesses. See docs/profile.md for all assumptions."""

import argparse
import csv
from itertools import pairwise, product
from pathlib import Path

import numpy as np
from joint_harmonics import RADII
from line_window import DATA, SCALE, A, area, event_table, load, weights
from nv_parity import TENSORS, carrier, tensor_transitions
from odmr import CARRIER, OPTIONS, subtract, traces

PROFILE = DATA.with_name("profile.csv")
# Radii in MHz, followed by weights on successive annuli, inside to outside.
SHAPE = (np.array([7, 9, 29, 55, 95, 157]), np.array([4, 29, 62, 25, -9, -135, -1000]) / 1000)
PAIR = (np.array([22, 50, 90, 120, 160]), np.array([20, 17, -17, -35, -85, -205]) / 20)
HEAD = [
    "figure",
    "p",
    "strip_pct",
    "baseline",
    "area_over_peak_MHz",
    *[f"shape_{i}" for i in range(7)],
    *[f"pair_{i}" for i in range(6)],
]


def boundaries(lo, hi, peak, radii):
    edges = np.r_[lo, peak - radii[::-1], peak + radii, hi]
    if not np.all(np.diff(edges) > 0):
        raise ValueError("the scan must contain all interior edges")
    return edges


def folded(values):
    """Fold the first axis of the bin masses about the middle bin."""
    mid = len(values) // 2
    return np.concatenate([values[mid : mid + 1], values[mid + 1 :] + values[:mid][::-1]])


def extract(path):
    for fig, p, xx, y in traces(path):
        if p not in (0.25, 0.5):
            continue
        x = xx - CARRIER
        peak = x[abs(x) <= 40][np.argmax(y[abs(x) <= 40])]
        for width, method in OPTIONS:
            h = subtract(x, y, width, method)
            total = area(x, h, x[0], x[-1])
            row = [fig, p, width, method, total / max(h)]
            for radii, _ in (SHAPE, PAIR):
                edges = boundaries(x[0], x[-1], peak, radii)
                masses = [area(x, h, a, b) for a, b in pairwise(edges)]
                row.extend(folded(np.array(masses)) / total)
            yield row


def measured():
    with PROFILE.open(newline="") as stream:
        record = csv.reader(stream)
        assert next(record) == HEAD
        for obs, row in zip(load(), record, strict=True):
            assert list(map(str, obs[:4])) == row[:4]
            values = np.array(row[4:], dtype=float)
            assert values.shape == (14,)
            for v in (values[1:8], values[8:]):
                np.testing.assert_allclose(v.sum(), 1, atol=1e-8, rtol=0)
            yield obs, values


def scenarios(field):
    """Use one hyperfine tensor for all sectors in a scenario."""
    for tensor, base in TENSORS.items():
        for signs in product([-1, 0, 1], repeat=4):
            components = np.array(base) + np.array(signs) * RADII[tensor]
            offsets, sectors = [], []
            for k in range(4):
                f, w = tensor_transitions(k, components, field)
                offsets.extend(f.ravel() - carrier(field))
                sectors.extend(np.outer(w.ravel() / 2**k, np.eye(4)[k]))
            yield np.array(offsets), np.array(sectors)


def gain_floor(diff, laws, support):
    """Least gain range permitting nonnegative gap at a useful shift.

    Columns of diff are numerator minus target times denominator by sector.
    Zero-gap rows can attain equality if their observed mass is positive.
    """
    positive = diff.clip(min=0) @ laws.T
    penalty = -diff.clip(max=0) @ laws.T
    if np.any((positive == 0) & (penalty == 0) & (support @ laws.T > 0)):
        return 1.0
    keep = positive > 0
    return max(1.0, np.min(penalty[keep] / positive[keep], initial=np.inf))


def pair_vertices(cap):
    """A superset of the vertices of the mean-1.5 laws restricted by rho <= cap."""
    laws = weights(0.5, 1, True)
    rho = (4 * (laws[:, 0] + laws[:, 3]) - 1) / 3
    points = list(laws[rho <= cap])
    for i, j in product(range(len(laws)), repeat=2):
        if rho[i] < cap < rho[j]:
            a = (cap - rho[i]) / (rho[j] - rho[i])
            points.append((1 - a) * laws[i] + a * laws[j])
    return np.array(points)


def score_mass(model, window, design):
    edges = boundaries(*window, design[0])
    table = folded(event_table(*model, edges).transpose(1, 0, 2))
    return np.einsum("i,ijk->jk", design[1], table), table.sum(axis=0)


def ceiling(score, area, laws, ratio=SCALE):
    """Maximize over shifts, candidate probability laws and gain corners."""
    gains = np.array(list(product([1, ratio], repeat=4)))
    candidates = (laws[:, None, :] * gains).reshape(-1, 4)
    num, den = score @ candidates.T, area @ candidates.T
    return np.max(np.divide(num, den, out=np.full_like(den, -np.inf), where=den > 0))


def evaluate(model, window, p, ratio, shape_target, pair_test):
    edges = boundaries(*window, np.array([A / 6, 3 * A / 4]))
    table = event_table(*model, edges)
    c, w = table[:, 2], table[:, 0] + table[:, -1]
    result = []
    if p == 0.5:
        assert np.all(c[:, 1:] <= 1.001 * w[:, 1:])
        assert np.all(w[:, 2] >= 0.494 * c[:, 0])
    result.append(gain_floor(c - ratio * w, weights(p, 1), w))
    result.append(ceiling(c, table.sum(axis=1), weights(p, 1)))
    s, d = score_mass(model, window, SHAPE)
    laws = weights(p, 1, True)
    result.append(ceiling(s, d, laws))
    result.append(gain_floor(s - shape_target * d, laws, d))
    if pair_test:
        s, d = score_mass(model, window, PAIR)
        result.append(ceiling(s, d, pair_vertices(0.6)))
    return result


def group(fig, p):
    pairs = [(row, extra) for row, extra in measured() if row[:2] == [fig, p]]
    rows, extra = zip(*pairs, strict=True)
    window = rows[0][4:7]
    assert len(rows) == 4 and all(row[4:7] == window for row in rows)
    features = np.array([row[7:] for row in rows])
    return window, features, np.array(extra)


def replay(fig, p, field):
    window, values, extra = group(fig, p)
    ratio = min(values[:, 0] / values[:, 3])
    shape = extra[:, 1:8] @ SHAPE[1]
    pair = extra[:, 8:] @ PAIR[1]
    # Any negative area can be set to zero with at most this change in score.
    target = min(shape - np.ptp(SHAPE[1]) * values[:, 4])
    use_pair = fig == 2 and p == 0.5
    print(f"Fig {fig}, p={p}, {field} T. Lowest C/W {ratio:.7f}")
    results = np.array(
        [evaluate(m, window, p, ratio, target, use_pair) for m in scenarios(field)]
    )
    assert len(results) == 324
    gain, band, score, needed = (
        results[:, 0].min(),
        results[:, 1].max(),
        results[:, 2].max(),
        results[:, 3].min(),
    )
    print("  required R for C/W, band ceiling", gain, band)
    print(
        "  shape range, corrected floor, ceiling, required R",
        min(shape),
        max(shape),
        target,
        score,
        needed,
    )
    if p == 0.5:
        print("  necessary d0 / d2", 3 * 0.494 * (ratio - 1.001))
        span = window[1] - window[0]
        pedestal = (values[:, 0] - 0.4) / (0.4 - A / (3 * span))
        peak = pedestal * extra[:, 0] / span
        print(
            "  flat pedestal to reach 0.400, area and peak fractions",
            (min(pedestal), max(pedestal)),
            (min(peak), max(peak)),
        )
        assert gain > (8.1 if fig == 2 else 3.3)
        assert np.min(values[:, 0] / (1 + values[:, 4])) > max(band, 0.4)
    if use_pair:
        lower = min(pair - np.ptp(PAIR[1]) * values[:, 4])
        upper = results[:, 4].max()
        print("  pair score, corrected floor and rho<=0.6 ceiling", pair, lower, upper)
        assert lower > 0.045 and upper < 0.002
        assert target > 0.004 and score < 0.0002 and needed > 1.88


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path)
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    if args.export:
        if not args.pdf:
            parser.error("--export requires --pdf")
        with args.export.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(HEAD)
            for row in extract(args.pdf):
                writer.writerow(row[:4] + [f"{v:.9f}" for v in row[4:]])
    else:
        if args.pdf:
            for obs, (row, extra) in zip(extract(args.pdf), measured(), strict=True):
                assert obs[:4] == row[:4]
                np.testing.assert_allclose(obs[4], extra[0], atol=0.005, rtol=0)
                np.testing.assert_allclose(obs[5:], extra[1:], atol=2e-6, rtol=0)
        for figure, field in [(2, 0.472), (3, 0.4721), (3, 0.473)]:
            for enrichment in (0.5, 0.25):
                replay(figure, enrichment, field)
