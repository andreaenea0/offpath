"""Plot the measured geometry trade-off and the exact stencil sensitivity."""

import csv
import gzip
from collections import Counter
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from offpath import load_phonopy
from offpath.aliasing import SourceGrid
from offpath.design import _catalogue, _shortest

ROOT = Path(__file__).resolve().parents[1]
INK = "#14283e"
BLUE = "#26577c"
GREEN = "#096f66"
GREY = "#536579"
RED = "#b6381b"


def gains():
    with gzip.open(ROOT / "data/phonix/designs.csv.gz", "rt") as f:
        return np.sort(
            [100 * (float(r["new_A"]) / float(r["old_A"]) - 1) for r in csv.DictReader(f)]
        )


def designs():
    a = load_phonopy(ROOT / "data/examples/2951.yaml.xz").primitive.cell
    cells, _, masks, pairs = _catalogue(4)
    d, scale = _shortest(a, 4, masks, len(cells))
    counts = Counter()
    for i, h in enumerate(cells):
        x, y, z = SourceGrid(h).numerators.T

        def sin(t):
            return np.array([0, 1, 0, -1])[t % 4]

        g = max(abs(sin(x) + sin(y) + 2 * sin(z) - sin(x + z) - sin(y + z)))
        counts[round((d[i] / scale**2) ** 0.5, 6), int(g), pairs[i]] += 1
    return counts


def plot():
    mpl.rcParams.update(
        {
            "mathtext.fontset": "stix",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.0, 3.95))
    fig.subplots_adjust(left=0.07, right=0.975, bottom=0.20, top=0.74, wspace=0.22)
    for ax, label, title, caption in [
        (
            a,
            "a",
            "Changing the shape at fixed size",
            "Phonix   /   4,721 eligible calculations",
        ),
        (b, "b", "The cost of targeting a signal", "CdGeO₃   /   35 cells of 80 atoms each"),
    ]:
        ax.text(
            -0.09,
            1.28,
            label,
            transform=ax.transAxes,
            color=RED,
            fontsize=14,
            fontweight="bold",
        )
        ax.text(
            -0.02, 1.28, title, transform=ax.transAxes, fontsize=18, fontfamily="STIXGeneral"
        )
        ax.text(-0.02, 1.13, caption, transform=ax.transAxes, color=GREY, fontsize=10)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="y", color="#d6e0e5", lw=0.7)
        ax.set_axisbelow(True)

    x = gains()
    y = np.arange(1, len(x) + 1) * 100 / len(x)
    a.set(xlim=(-17, 74), ylim=(-2, 103), xticks=[-10, 0, 20, 40, 60])
    a.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    a.set_xlabel("Change in shortest image distance  (%)", labelpad=8)
    a.axvline(0, color=GREY, lw=0.8, ls="--")
    a.fill_between(x, y, step="post", color=BLUE, alpha=0.075)
    a.step(x, y, where="post", color=BLUE, lw=1.8)
    a.text(-14, 86, "Cumulative share", color=BLUE, fontsize=10)
    xm = np.median(x)
    a.plot(xm, 50, marker="o", color=GREEN, ms=6)
    a.text(xm + 3, 43, f"Median  +{xm:.1f}%", color=GREEN, fontsize=11)
    a.text(3, 7, "262 shorter", color=RED, fontsize=10)
    a.plot([0, 2], [5.55, 9.2], color=RED, lw=0.8)
    b.set(xlim=(5.0, 10.96), ylim=(-0.84, 5.03), xticks=[6, 7, 8, 9, 10])
    b.set_yticks([0, 2, 4])
    b.set_xlabel("Shortest image distance  (Å)", labelpad=8)
    b.text(5.1, 4.38, r"Stencil gain  $\max |g|$", fontsize=10, color=GREY)
    counts = designs()
    for (distance, gain, pairs), multiplicity in counts.items():
        offset = 0
        if (distance, gain, 1 - pairs) in counts:
            offset = 0.28 if pairs else -0.28
        b.scatter(
            distance,
            gain + offset,
            s=44 * multiplicity,
            marker="o" if pairs else "s",
            facecolors=GREEN if pairs else "white",
            edgecolors=GREEN if pairs else BLUE,
            linewidths=1.4,
            zorder=4,
        )
    b.annotate(
        "",
        (9.692, 3.75),
        (9.692, 0.23),
        arrowprops={"arrowstyle": "->", "color": RED, "lw": 1.2},
    )
    b.text(9.48, 2.67, "Same distance", ha="right", fontsize=10, color=RED)
    b.text(9.89, 4.13, r"$q_4$", color=GREEN, fontsize=15)
    b.text(9.52, -0.58, "Source", color=BLUE, fontsize=10, ha="right")
    b.plot([9.55, 9.65], [-0.46, -0.18], color=BLUE, lw=0.75)
    for j, (name, c, marker) in enumerate(
        [("All self-inverse", BLUE, "s"), ("One opposite pair", GREEN, "o")]
    ):
        b.plot(5.25, 3.60 - 0.63 * j, marker, color=c, mfc="white" if not j else c, ms=6)
        b.text(5.50, 3.60 - 0.63 * j, name, va="center", color=c, fontsize=10)
    fig.savefig(ROOT / "docs/figures/design.png", dpi=225, facecolor="white")


if __name__ == "__main__":
    plot()
