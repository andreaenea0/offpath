"""Original diagram, analytical level set and derived spectral statistics."""

from itertools import permutations
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from odmr import read, relaxed_limits
from shell_spectrum import OUTER, SPLITTING_MHZ, matched

OUT = Path(__file__).resolve().parents[1] / "docs/figures/shells.png"
INK, TEAL, RED, GRAY, PALE = "#182f47", "#00776f", "#ae4225", "#51677b", "#c5d2d7"


def heading(fig, x, letter, title):
    fig.text(x, 0.914, letter, weight="bold", fontsize=14)
    fig.text(x + 0.025, 0.914, title, fontsize=13.0, weight="medium")


def projection(ax):
    """Orthogonal projection along N to V, scaled to unit inner radius."""
    # The directions of u_i are 120 degrees apart in this projection.
    theta = np.pi / 2 + np.arange(3) * 2 * np.pi / 3
    inner = np.column_stack((np.cos(theta), np.sin(theta)))
    neighbours = list(permutations(range(3), 2))
    outer = np.array([inner[i] - inner[j] for i, j in neighbours])
    for coords, color, size, spins in (
        (outer, INK, 145, [i + j == 2 for i, j in neighbours]),
        (inner, TEAL, 192, [False, True, False]),
    ):
        order = np.argsort(np.arctan2(coords[:, 1], coords[:, 0]))
        ax.plot(*coords[np.r_[order, order[0]]].T, color=color, alpha=0.56, lw=1.1)
        if color == TEAL:
            for xy in coords:
                ax.plot(*np.array([[0, 0], xy]).T, color=color, lw=1.0, alpha=0.5)
        ax.scatter(
            *coords.T,
            s=size,
            fc=[color if h else "white" for h in spins],
            ec=color,
            lw=1.7,
            zorder=5,
        )
    ax.scatter(0, 0, marker="x", c=RED, s=85, lw=2, zorder=6)
    ax.text(0.22, 0.03, "NV", color=RED, fontsize=10, va="center")
    ax.text(1.34, 1.31, r"$L=2$", fontsize=14)
    ax.text(0.42, 0.73, r"$K=1$", color=TEAL, fontsize=14)
    ax.set(xlim=(-2.05, 2.25), ylim=(-1.96, 1.94), aspect="equal")
    ax.axis("off")


def arguments(ax):
    t = np.linspace(0, 0.020, 500)
    times, _ = matched()
    y = np.cos(np.pi * OUTER * t) ** 2
    ax.plot(t * 1000, np.cos(np.pi * SPLITTING_MHZ * t) * y, lw=2.1, color=INK)
    ax.axhline(0, lw=0.6, c=PALE, zorder=-2)
    ax.axhline(0.4, lw=1, c=TEAL, dashes=(3, 2), zorder=-1)
    for i, t0 in enumerate(times * 1000):
        ax.plot([t0, t0], [-1, 0.4], color=GRAY, lw=0.8, dashes=(2, 3))
        ax.text(
            t0,
            -0.96,
            r"$t_" + str(i + 1) + "$",
            color=INK,
            fontsize=14,
            ha="center",
            va="bottom",
            bbox={"fc": "white", "ec": "none", "pad": 1.5},
        )
        ax.scatter(t0, 0.4, s=62, ec="white", fc=TEAL, zorder=3)
    ax.text(6.32, 0.52, r"$c=0.4$", color=TEAL, fontsize=13.5)
    ax.set(
        xlim=(0, 20),
        ylim=(-1, 1.05),
        xticks=[0, 5, 10, 15, 20],
        yticks=[-1, -0.5, 0, 0.5, 1],
        xlabel="Fourier time (ns)",
        ylabel=r"$x(t)\,y(t)^2$",
    )


def amplitudes(ax):
    rows = list(read())
    for y, p in ((1.0, 0.25), (0.0, 0.5)):
        for fig, level, color, marker in ((2, y + 0.135, RED, "o"), (3, y - 0.135, INK, "D")):
            values = [np.hypot(*row[4:6]) for row in rows if row[:2] == [fig, p]]
            fields = (0.472,) if fig == 2 else (0.4721, 0.473)
            limit = max(relaxed_limits(p, k, f)[1] for f in fields for k in range(1, 5))
            ax.plot([0, limit], [level] * 2, color="#daebe8", lw=11, solid_capstyle="butt")
            ax.plot([limit] * 2, [level - 0.106, level + 0.106], c=TEAL, lw=1.7)
            ax.plot([min(values), max(values)], [level] * 2, color=color, lw=1.8)
            ax.scatter(
                values[0], level, s=50, marker=marker, c=color, ec="white", lw=0.8, zorder=5
            )
            ax.text(
                max(limit, values[0]) + 0.014,
                level,
                f"{values[0]:.3f}",
                va="center",
                color=color,
                fontsize=10,
            )
    ax.axhline(0.5, color=PALE, lw=0.6, zorder=-5)
    ax.set(
        xlim=(0, 0.37),
        ylim=(-0.47, 1.48),
        yticks=[0, 1],
        yticklabels=["50%", "25%"],
        xticks=[0, 0.1, 0.2, 0.3],
        xlabel=r"First Fourier magnitude  $|C_1|$",
    )
    ax.tick_params(axis="y", length=0, pad=6)


def main():
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "stix",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": GRAY,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.linewidth": 0.75,
            "font.size": 11,
            "axes.labelpad": 6,
        }
    )
    fig = plt.figure(figsize=(12.2, 3.8))
    heading(fig, 0.019, "a", "Two carbon shells")
    heading(fig, 0.313, "b", "Synthetic spectrum")
    heading(fig, 0.669, "c", "Published ¹³C spectra")
    projection(fig.add_axes([0.013, 0.177, 0.263, 0.69]))
    arguments(fig.add_axes([0.351, 0.255, 0.255, 0.57]))
    amplitudes(fig.add_axes([0.695, 0.255, 0.285, 0.57]))
    fig.text(0.148, 0.146, "View along [111]", ha="center", color=GRAY, fontsize=10.4)
    for x, label, filled in [(0.084, "¹²C", False), (0.162, "¹³C", True)]:
        fig.add_artist(
            plt.Line2D(
                [x],
                [0.078],
                marker="o",
                mec=INK,
                mfc=INK if filled else "white",
                mew=1.35,
                ms=8,
                transform=fig.transFigure,
            )
        )
        fig.text(x + 0.011, 0.078, label, va="center", fontsize=10.7)
    for x, label, color, marker in [
        (0.688, "Fig. 2b", RED, "o"),
        (0.782, "Fig. 3", INK, "D"),
        (0.863, "Model limit", TEAL, "|"),
    ]:
        fig.add_artist(
            plt.Line2D(
                [x],
                [0.078],
                marker=marker,
                mec=color,
                mfc=color,
                mew=1.7 if marker == "|" else 1,
                ms=11 if marker == "|" else 6,
                transform=fig.transFigure,
            )
        )
        fig.text(x + 0.011, 0.078, label, va="center", fontsize=10.4, color=color)
    fig.text(
        0.479,
        0.069,
        r"Assumed outer splitting  $B=14$ MHz",
        ha="center",
        color=GRAY,
        fontsize=10.5,
    )
    fig.savefig(OUT, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
