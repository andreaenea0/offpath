"""Make the domain and window figures from model sums and archived statistics."""

from itertools import combinations
from pathlib import Path

import dipolar
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from domain_pairs import X_BAND
from line_window import A, simple
from profile_bounds import group
from shell_figure import GRAY, INK, PALE, RED, TEAL, heading

DEST = Path(__file__).resolve().parents[1] / "docs/figures"


def style():
    mpl.rcParams.update(
        {
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.labelcolor": INK,
            "axes.edgecolor": GRAY,
            "mathtext.fontset": "stix",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.8,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "font.family": "DejaVu Sans",
            "axes.axisbelow": True,
            "axes.unicode_minus": True,
        }
    )


def tetrahedron(ax, y, count):
    points = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    view = np.array([0.24, 0.87, 0.43])
    view /= np.linalg.norm(view)
    side = np.cross(view, [0, 0, 1])
    side /= np.linalg.norm(side)
    xy = points @ np.array([side, np.cross(side, view)]).T * 0.334 + [0.67, y]
    depth = points @ view
    back = np.argsort(depth)[:2]
    for i, j in combinations(range(4), 2):
        rear = i in back and j in back
        ax.plot(*xy[[i, j]].T, ls=(0, (3, 3)) if rear else "-", lw=1, c=PALE, zorder=1)
    for pt in xy:
        ax.plot([0.67, pt[0]], [y, pt[1]], color=GRAY, lw=1.35, zorder=2)
    ax.scatter(0.67, y, s=48, fc=GRAY, ec="white", zorder=3)
    for k, i in enumerate(np.argsort(depth)):
        ax.scatter(
            *xy[i],
            s=146 if k < 2 else 188,
            ec=TEAL,
            fc=TEAL if i < count else "white",
            lw=1.6,
            zorder=4,
        )
    ax.text(
        1.47, y + 0.09, "Balanced" if count == 2 else "Violation", weight="medium", fontsize=12
    )
    ax.text(1.47, y - 0.16, f"{count} heavy atoms", color=GRAY, fontsize=10.4)


def angular(t, sums):
    z = np.deg2rad(t)
    h = (3 * (np.cos(z) ** 4 + np.sin(z) ** 4 / 2) - 1) / 2
    correction = sums.ordered()
    axes = [
        float((v + w).value) * dipolar.unit(3.567, 10.705) / 2e6
        for v, w in zip(sums.pure, correction, strict=True)
    ]
    return axes[1] + h * (axes[0] - axes[1])


def domains():
    fig = plt.figure(figsize=(13.25, 4.35))
    heading(fig, 0.022, "a", "Four neighbours")
    heading(fig, 0.336, "b", "One NMR curve")
    heading(fig, 0.686, "c", "What a local probe sees")
    ax = fig.add_axes([0.018, 0.135, 0.275, 0.70], aspect="equal")
    ax.set(xlim=(0, 3.04), ylim=(-0.05, 2.52))
    ax.axis("off")
    tetrahedron(ax, 1.93, 2)
    tetrahedron(ax, 0.56, 3)
    for x, label, fc in [(0.053, "¹²C", "white"), (0.144, "¹³C", TEAL)]:
        fig.add_artist(
            plt.Line2D(
                [x],
                [0.076],
                marker="o",
                mec=TEAL,
                mfc=fc,
                mew=1.4,
                ms=8,
                transform=fig.transFigure,
            )
        )
        fig.text(x + 0.014, 0.076, label, va="center", fontsize=11)
    ax = fig.add_axes([0.337, 0.236, 0.253, 0.54])
    sums = dipolar.lattice()
    t = np.linspace(0, 90, 361)
    peak = np.rad2deg(np.arctan(np.sqrt(2)))
    ax.plot(t, angular(t, sums), color=INK, lw=2.3)
    angles = np.array([0, peak, 90])
    ax.scatter(
        angles, angular(angles, sums), s=43, fc="white", ec=INK, lw=1.5, zorder=3, clip_on=False
    )
    ax.set(
        xlim=(0, 90),
        ylim=(0, 8),
        xticks=angles,
        xticklabels=["[001]", "[111]", "[110]"],
        yticks=np.arange(0, 9, 2),
    )
    ax.set_xlabel("Field direction", labelpad=9)
    ax.grid(axis="y", lw=0.6, color=PALE)
    ax.text(0, 1.075, "Second moment  (kHz²)", transform=ax.transAxes, color=GRAY)
    ax.text(36, 2.95, "Same at every\ndefect fraction", color=INK, fontsize=10.8, va="center")
    ax = fig.add_axes([0.686, 0.236, 0.276, 0.54])
    x = np.arange(101)
    lo, hi = [float((1 + 3 * b) / 4) for b in X_BAND]
    ax.fill_between(x, x * lo, x * hi, color="#d3ebe6", linewidth=0)
    ax.plot(x, lo * x, c=TEAL, lw=1.3)
    ax.plot(x, hi * x, c=TEAL, lw=1.3)
    ax.axhline(25, c=GRAY, lw=1, ls=(0, (3, 3)))
    ax.plot([25 / hi, 25 / lo], [25, 25], c=RED, lw=3)
    ax.scatter([25 / hi, 25 / lo], [25, 25], color=RED, s=30, zorder=3)
    ax.text(4, 32, "Random triples", fontsize=10.5, color=RED)
    ax.text(60, 47, "Same NMR", fontsize=10.5, color=TEAL, rotation=26)
    ax.set(xlim=(0, 100), ylim=(0, 60), xticks=[0, 25, 50, 75, 100], yticks=[0, 15, 30, 45, 60])
    ax.set_xlabel("Tetrahedra violating the rule  (%)", labelpad=9)
    ax.text(0, 1.075, "All three isotopes identical  (%)", transform=ax.transAxes, color=GRAY)
    fig.savefig(DEST / "domains.png", dpi=200, facecolor="white")
    plt.close(fig)


def window():
    fig = plt.figure(figsize=(12.9, 4.2))
    heading(fig, 0.03, "a", "Where the area goes")
    heading(fig, 0.399, "b", "A prediction at two powers")
    heading(fig, 0.735, "c", "How much baseline?")
    ax = fig.add_axes([0.04, 0.24, 0.286, 0.53])
    # Secular independent-occupancy sticks at p=1/2 for geometry only.
    from math import comb

    masses = [comb(6, k) / 64 for k in range(7)]
    offsets = np.arange(-3, 4) * A / 2
    ax.axvspan(-A / 6, A / 6, facecolor="#d3ebe6")
    for sign in (-1, 1):
        ax.axvspan(sign * 3 * A / 4, sign * 201, facecolor="#f9eae1")
    for x, y in zip(offsets, masses, strict=True):
        color = RED if abs(x) >= 0.75 * A else TEAL if x == 0 else INK
        ax.plot([x, x], [0, y], lw=1.7, color=color)
        ax.scatter(x, y, s=35, c=color, clip_on=False, zorder=3)
    for x, label, col in [(-147, "Wing", RED), (0, "Core", TEAL), (147, "Wing", RED)]:
        ax.text(x, 0.364, label, ha="center", color=col, fontsize=10.4)
    ax.set(xlim=(-201, 201), ylim=(0, 0.405), xticks=[-200, -100, 0, 100, 200], yticks=[])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Offset from peak  (MHz)", labelpad=9)
    ax.text(
        0.5,
        1.08,
        "Illustration · secular model at 50%",
        color=GRAY,
        ha="center",
        transform=ax.transAxes,
        fontsize=10.5,
    )
    ax = fig.add_axes([0.403, 0.24, 0.254, 0.53])
    last = fig.add_axes([0.735, 0.24, 0.227, 0.53])
    for i, p in enumerate((0.25, 0.5)):
        for fig_no, field in [(2, 0.472), (3, 0.4721)]:
            support, values, extra = group(fig_no, p)
            x = 2 * i + (fig_no - 2)
            limit = simple([None, p, None, None, *support], field)[1][:, 0].max()
            vals = values[:, 0]
            col = TEAL if p == 0.25 else RED
            if fig_no == 2:
                ax.plot([x - 0.38, x + 1.38], [limit * 100] * 2, lw=1.7, c=INK)
                ax.text(
                    x + 0.5, limit * 100 + 1.45, "Ceiling", fontsize=9.4, color=INK, ha="center"
                )
            ax.plot([x, x], [min(vals) * 100, max(vals) * 100], c=col, lw=2.2)
            ax.scatter(x, vals.mean() * 100, c=col, s=42, clip_on=False, zorder=3)
            if p == 0.5:
                length = support[1] - support[0]
                z = np.linspace(0, 6.1, 100)
                added = (z[None, :] / 100) * length / extra[:, 0, None]
                ratio = 100 * (vals[:, None] + A / (3 * length) * added) / (1 + added)
                last.fill_between(
                    z,
                    ratio.min(axis=0),
                    ratio.max(axis=0),
                    color=RED if fig_no == 2 else GRAY,
                    alpha=0.18,
                )
                last.plot(z, ratio.mean(axis=0), color=RED if fig_no == 2 else GRAY, lw=1.9)
                last.text(
                    0.05,
                    ratio[0, 0] + (1.0 if fig_no == 2 else -2.6),
                    "2(b)" if fig_no == 2 else "3",
                    color=RED if fig_no == 2 else GRAY,
                )
    ax.set(
        ylim=(34, 68),
        xlim=(-0.55, 3.55),
        xticks=range(4),
        xticklabels=["2(b)", "3", "2(b)", "3"],
        yticks=[40, 50, 60],
    )
    ax.text(0.25, -0.28, "25%  ¹³C", ha="center", transform=ax.transAxes)
    ax.text(0.75, -0.28, "50%  ¹³C", ha="center", transform=ax.transAxes)
    ax.axvline(1.5, color=PALE, lw=0.8)
    last.set(ylim=(34, 55), xlim=(0, 6), xticks=[0, 2, 4, 6], yticks=[35, 40, 45, 50, 55])
    last.axhline(40, c=INK, lw=1, ls=(0, (4, 3)))
    last.set_xlabel("Restored floor  (% of peak)", labelpad=9)
    for a in (ax, last):
        a.text(0, 1.08, "Core area  (% of scan)", transform=a.transAxes, color=GRAY)
        a.grid(axis="y", color=PALE, lw=0.6)
    fig.savefig(DEST / "window.png", dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    style()
    domains()
    window()
