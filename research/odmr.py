"""Replay a spacing test and a Fourier null on Parker et al., arXiv:1708.00561v1, Fig. 2b.

Only --pdf requires PyMuPDF. No PDF, spectra or original artwork are redistributed.
See docs/odmr-protocol.md for the decision record and docs/odmr.md for limitations.
"""

import argparse
import csv
import hashlib
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from nv_parity import SPLITTING_MHZ as A
from nv_parity import carrier, lines, transitions

DATA = Path(__file__).resolve().parents[1] / "data/carbon/odmr.csv"
DIGEST = "cbaadfd13577073ae26a7f624581d77e96fa480450858564d4401f596fa604e9"
CARRIER = 16100.0
# Vector stroke numbers in order of increasing nominal enrichment. One split path.
PATHS = {0.011: [73], 0.1: [151], 0.25: [222, 221], 0.5: [297], 1.0: [370]}
WINDOWS = np.array([-3, -1, 1, 3]) * A / 2
OPTIONS = [(w, method) for w in (5, 10) for method in ("line", "constant")]
FOLLOWUP = {0.25: [1705], 0.5: [2581]}
GRIDS = {0.25: [1817, 1829, 1841, 1848, 1859], 0.5: [2700, 2712, 2724, 2731, 2742]}
FIELDS = [
    "figure",
    "p",
    "strip_pct",
    "method",
    "re1",
    "im1",
    "re3",
    "im3",
    *[f"peak{i}_MHz" for i in range(4)],
]


def traces(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("use the pinned arXiv:1708.00561v1 PDF")
    import pymupdf

    with pymupdf.open(path) as doc:
        for fig, paths in [(2, PATHS), (3, FOLLOWUP)]:
            strokes = {d["seqno"]: d for d in doc[fig + 3].get_drawings()}
            yield from calibrated(strokes, fig, paths)


def calibrated(strokes, fig, paths):
    for p, ids in paths.items():
        labels = (
            np.arange(15800, 16401, 100) if fig == 2 else CARRIER + np.arange(-200, 201, 100)
        )
        grid = [strokes[i]["rect"].x0 for i in (range(75, 106, 5) if fig == 2 else GRIDS[p])]
        scale, offset = np.polyfit(grid, labels, 1)
        np.testing.assert_allclose(
            np.polyval([scale, offset], grid), labels, atol=0.005, rtol=0
        )
        vertices = []
        for i in ids:
            segments = strokes[i]["items"]
            for kind, a, b in segments:
                if kind != "l" or (
                    vertices and np.linalg.norm(np.subtract(a, vertices[-1])) > 0.001
                ):
                    raise ValueError("unexpected path or discontinuity")
                if not vertices:
                    vertices.append(a)
                vertices.append(b)
        x, y = np.array(vertices).T
        if not np.all(np.diff(x) > 0):
            raise ValueError("the path doubles back")
        yield fig, p, scale * x + offset, -y


def subtract(x, y, width, method):
    """Mean points use uniform frequency weight even on simplified PDF paths."""
    dx = (x[-1] - x[0]) * width / 100

    def mean(lo, hi):
        z = np.r_[lo, x[(x > lo) & (x < hi)], hi]
        h = np.interp(z, x, y)
        return np.dot(np.diff(z), h[1:] + h[:-1]) / (2 * dx)

    a, b = mean(x[0], x[0] + dx), mean(x[-1] - dx, x[-1])
    if method == "constant":
        return y - (a + b) / 2
    return y - (a + (b - a) * (x - x[0] - dx / 2) / (x[-1] - x[0] - dx))


def fourier(x, y):
    """Integrate each linear segment analytically using sinc and its derivative."""
    length = np.diff(x)
    mid = x[:-1] + length / 2 - CARRIER
    value = (y[:-1] + y[1:]) / 2
    area = np.dot(value, length)
    if area <= 0:
        raise ValueError("nonpositive integrated contrast")
    w = 2 * np.pi * np.array([[1], [3]]) / A
    z = w * length / 2
    sinc = np.sinc(z / np.pi)
    slope = (sinc - np.cos(z)) / z
    terms = value * sinc + 0.5j * np.diff(y) * slope
    return (np.exp(1j * w * mid) * terms) @ length / area


def quartet(freq, weight, *, centroid=False):
    points = []
    for delta in WINDOWS:
        center = (carrier() if centroid else CARRIER) + delta
        mask = abs(freq - center) <= 40
        f, w = freq[mask], weight[mask]
        points.append(np.average(f, weights=w) if centroid else f[np.argmax(w)])
    return np.array(points)


def extract(path):
    for fig, p, x, y in traces(path):
        peaks = quartet(x, y) if p == 1 else [0] * 4
        for width, method in OPTIONS:
            a, b = fourier(x, subtract(x, y, width, method))
            yield [fig, p, width, method, a.real, a.imag, b.real, b.imag, *peaks]


def spin(p, tensor=1):
    """Unbroadened characteristic function of the independent-occupancy spin model."""
    result = np.zeros(2, complex)
    for k in range(4):
        f, weight = np.array(lines(k, tensor)).T
        phase = np.outer([1, 3], 2j * np.pi * (f - carrier()) / A)
        result += comb(3, k) * p**k * (1 - p) ** (3 - k) * (np.exp(phase) @ weight)
    return result


def read():
    with DATA.open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == FIELDS
        for fig, p in [(2, p) for p in PATHS] + [(3, p) for p in FOLLOWUP]:
            for width, method in OPTIONS:
                row = next(rows)
                assert row[:4] == [str(fig), str(p), str(width), method]
                yield [fig, p, width, method, *map(float, row[4:])]
        assert next(rows, None) is None


def replay(rows):
    for p in PATHS:
        block = np.array([r[4:] for r in rows if r[:2] == [2, p]])
        fundamental = np.hypot(*block[:, :2].T)
        sec = abs(1 - 2 * p) ** 3
        full = abs(spin(p)[0])
        print(
            f"p={p:.3f}  |C1|={fundamental[0]:.6f}  range={fundamental.min():.6f}.."
            f"{fundamental.max():.6f}  secular<={sec:.6f}  spin<={full:.6f}"
        )
        if p == 0.5:
            for cap in (sec, full):
                print("   excess over bound in signal units", (fundamental - cap) * 256)
        if p == 1:
            assert np.all(block[:, 4:] == block[0, 4:])
            observed = np.diff(block[0, 4:])
    expected = np.diff(quartet(*np.array(lines(3)).T, centroid=True))
    print("Gaps (MHz) observed", observed, "spin", expected)
    for tag, gaps in (("equal", np.full(3, A)), ("spin", expected)):
        error = np.max(abs(gaps - observed))
        print(f"{tag} maximum error {error:.3f} MHz, within 10 MHz: {error <= 10}")


def relaxed_limits(p, tensor, field=0.472):
    """Allow arbitrary initial populations, then even adversarial loss among K=3.

    For fixed K<3, the allowed phasors form a convex hull. Enlarge the K=3
    contribution to arbitrary mixtures of its individual transition phasors.
    After normalization the worst case lies at a vertex. See docs/odmr.md.
    """
    coefficients = []
    for k in range(4):
        f, weights = transitions(k, tensor, field)
        unit = np.exp(2j * np.pi * (f - carrier(field)) / A)
        coefficients.append(
            comb(3, k) * p**k * (1 - p) ** (3 - k) * (unit * weights).sum(axis=0)
        )
    inner = np.array([sum(v) for v in product(*coefficients[:3])])
    full = np.max(abs(inner[:, None] + coefficients[3]))
    deleted = np.max(abs(inner)) / (1 - p**3)
    arbitrary = np.max(abs(inner[:, None] + p**3 * unit.ravel()))
    return full, max(deleted, arbitrary)


def controls(rows):
    for fig, p in ((2, 0.25), (2, 0.5), (3, 0.25), (3, 0.5)):
        values = [np.hypot(*r[4:6]) for r in rows if r[:2] == [fig, p]]
        print(f"Fig {fig} p={p}, |C1|={min(values):.6f}..{max(values):.6f}")
        for field in [0.472] if fig == 2 else [0.4721, 0.473]:
            full, loss = np.max([relaxed_limits(p, t, field) for t in range(1, 5)], axis=0)
            missing = max(0.0, (min(values) - loss) * (1 - p**3) / (1 + min(values)))
            print(
                f"{field} T: full {full:.6f}, K=3 censoring {loss:.6f}, "
                f"required loss at K<3 at least {missing:.6f}"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pdf", type=Path, help="check the archived statistics against the source"
    )
    parser.add_argument("--export", type=Path, help="write the statistics extracted from --pdf")
    args = parser.parse_args()
    if args.export:
        if not args.pdf:
            parser.error("--export requires --pdf")
        with args.export.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(FIELDS)
            for row in extract(args.pdf):
                writer.writerow(row[:4] + [f"{v:.8f}" for v in row[4:]])
    else:
        saved = list(read())
        if args.pdf:
            for raw, ref in zip(extract(args.pdf), saved, strict=True):
                assert raw[:4] == ref[:4]
                np.testing.assert_allclose(raw[4:8], ref[4:8], atol=2e-6, rtol=0)
                np.testing.assert_allclose(raw[8:], ref[8:], atol=0.005, rtol=0)
        replay(saved)
        controls(saved)
