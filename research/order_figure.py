"""Regenerate the isotope-order figure from the direct DFPT responses."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from isotope_order import GRID, blocks, texture
from one_pair import estimate

OUT = Path(__file__).resolve().parents[1] / "docs/figures/isotope-order.png"
INK, TEAL, RUST, GRAY, PALE = "#162f45", "#00786e", "#b14321", "#526476", "#c8d1d6"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "stix",
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": INK,
        "axes.edgecolor": GRAY,
        "text.color": INK,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.linewidth": 0.75,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
    }
)


def title(fig, x, letter, text):
    fig.text(x, 0.903, letter, weight="bold", fontsize=15)
    fig.text(x + 0.024, 0.903, text, fontsize=15, fontfamily="DejaVu Serif")


def pattern(ax):
    # [100] projection. A lies on the integer lattice of a/2 units,
    # B at its plaquette centres. Vertical z and horizontal y.
    for j in range(2):
        pts = np.indices((4, 4)).reshape(2, -1).T
        x, y = (pts + 0.5 * j).T
        colors = np.where(pts[:, j] % 2 == 0, TEAL, RUST)
        ax.scatter(
            x, y, marker="o" if j == 0 else "s", s=92, fc=colors, ec="white", lw=0.8, zorder=3
        )
    for i in range(4):
        ax.plot([i, i], [0, 3], color=PALE, zorder=0, lw=1.1)
        ax.plot([0.5, 3.5], [i + 0.5, i + 0.5], color=PALE, zorder=0, lw=1.1)
    ax.annotate(
        "A",
        (0, 3),
        (-0.55, 3.42),
        arrowprops={"arrowstyle": "-", "color": GRAY, "lw": 0.8, "shrinkB": 6},
        fontsize=11,
    )
    ax.annotate(
        "B",
        (3.5, 3.5),
        (3.96, 3.5),
        va="center",
        arrowprops={"arrowstyle": "-", "color": GRAY, "lw": 0.8, "shrinkB": 6},
        fontsize=11,
    )
    for i, c, text in [(0, TEAL, r"$^{12}$C"), (2, RUST, r"$^{13}$C")]:
        ax.scatter(i, -0.72, fc=c, s=62)
        ax.text(i + 0.23, -0.72, text, va="center", fontsize=13)
    ax.set(xlim=(-0.6, 4.27), ylim=(-1.05, 3.94), aspect="equal")
    ax.set_axis_off()


def polarization(ax, h):
    _, (u, v, zero) = texture(h)
    ax.axhline(0, color=GRAY, lw=0.8)
    ax.plot(GRID, u, c=TEAL, lw=2, label=r"$Y,\ Z$")
    ax.plot(GRID, v, c=RUST, lw=1.7, label=r"$Z,\ Y$")
    ax.plot(GRID, zero, c=INK, lw=1.35, ls="--", label=r"$Y,\ Y$")
    ax.set(
        xlim=(32.1, 35.65),
        ylim=(-0.36, 0.40),
        xlabel="Frequency (THz)",
        ylabel="Signed spectral weight",
    )
    ax.set_xticks([32.5, 33.5, 34.5, 35.5])
    ax.set_yticks([-0.3, -0.15, 0, 0.15, 0.3], ["−0.30", "−0.15", "0", "0.15", "0.30"])
    ax.legend(
        loc="upper center",
        frameon=False,
        fontsize=11,
        ncols=3,
        handlelength=1.45,
        columnspacing=1.2,
        handletextpad=0.45,
        bbox_to_anchor=(0.5, 1.10),
    )


def exchange(ax, h):
    ns = np.array([6, 8, 10, 12, 16, 24, 32])
    x = 2 * ns**3
    ax.axhline(0, color=GRAY, lw=0.75)
    # Continuous curves display the analytic dependence on 1/N.
    curve = np.geomspace(x[0], x[-1], 300)
    ax.plot(curve, 4000 / curve, lw=1.7, c=INK)
    ax.plot(curve, 1000 * estimate(h, (curve / 2) ** (1 / 3)), c=RUST, lw=1.65)
    ax.scatter(x, 4000 / x, s=32, color=INK, edgecolor="white", lw=0.5, zorder=4)
    ax.scatter(x, 1000 * estimate(h, ns), s=32, color=RUST, edgecolor="white", lw=0.5, zorder=4)
    ax.text(3100, 2.1, "Exact order", c=INK, fontsize=11)
    ax.text(2600, -2.15, "Angular estimate", c=RUST, fontsize=11)
    ax.axvline(1024, ls=":", color=GRAY, lw=0.85, zorder=-1)
    ax.set(
        xscale="log",
        xlim=(360, 80000),
        ylim=(-5.8, 10.3),
        ylabel=r"Order  ($\times 10^{-3}$)",
        xlabel="Atoms in the periodic cell",
    )
    ax.set_xticks([432, 1024, 8192, 65536], ["432", "1,024", "8,192", "65,536"])
    ax.set_yticks([-5, 0, 5, 10])
    ax.minorticks_off()


def render():
    h = blocks("NC")
    fig = plt.figure(figsize=(13.2, 4.10), facecolor="white")
    title(fig, 0.022, "a", "Equal fractions")
    title(fig, 0.294, "b", "Exchanging the axes")
    title(fig, 0.663, "c", "One isotope exchange")
    pattern(fig.add_axes([0.008, 0.055, 0.24, 0.805]))
    polarization(fig.add_axes([0.323, 0.196, 0.269, 0.57]), h)
    exchange(fig.add_axes([0.699, 0.196, 0.267, 0.606]), h)
    fig.savefig(OUT, dpi=180, facecolor="white", metadata={"Software": "OffPath"})


if __name__ == "__main__":
    render()
