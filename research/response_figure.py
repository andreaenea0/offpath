"""Measured and extrapolated odd responses. Regenerate after prediction.py."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from prediction import ARCHIVE, HOLDOUT, POINT, axial, columns

OUT = Path(__file__).resolve().parents[1] / "docs/figures"
INK = "#14283e"
BLUE = "#26577c"
GREEN = "#096f66"
GREY = "#536579"
RED = "#b6381b"
PALE = "#cfdadf"


def plot():
    a, _ = columns(ARCHIVE, (1, 1, 1), 3, 900)
    b, _ = columns(HOLDOUT, POINT, 4, 900)
    u, v = axial(a), axial(b)
    r = 4 / (3 * np.sqrt(3))
    mpl.rcParams.update(
        {
            "mathtext.fontset": "stix",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 3.95))
    fig.subplots_adjust(left=0.07, right=0.975, bottom=0.2, top=0.74, wspace=0.2)
    for ax, label, title, caption in [
        (left, "a", "One component transfers", r"Odd response at $(2,2,1)/4$   (THz$^2$)"),
        (right, "b", "The response changes direction", "Axial vectors in their common plane"),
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
    left.set(xlim=(-0.205, 0.30), ylim=(-0.56, 2.82))
    left.set_yticks([2, 1, 0], [r"$A_{zy}$", r"$A_{xz}$", r"$A_{yx}$"], fontsize=15)
    left.set_xticks(np.arange(-0.2, 0.31, 0.1))
    left.axvline(0, color=PALE, lw=0.9)
    for i, (pred, obs) in enumerate(zip(r * u, v)):
        y = 2 - i
        left.axhline(y, color=PALE, lw=0.7)
        left.plot([pred, obs], [y, y], color=RED, lw=1.5)
        left.plot([pred], [y], "o", ms=10, markeredgewidth=1.5, mec=BLUE, mfc="white")
        left.plot([obs], [y], "o", ms=6, color=GREEN)
        left.text(
            obs,
            y + 0.21,
            f"{obs:+.3f}".replace("-", "−"),
            ha="center",
            color=GREEN,
            fontsize=10,
        )
        left.text(
            pred,
            y - 0.34,
            f"{pred:+.3f}".replace("-", "−"),
            ha="center",
            color=BLUE,
            fontsize=10,
        )
    left.plot(-0.192, 2.57, "o", ms=8, mec=BLUE, mfc="white", markeredgewidth=1.4)
    left.text(-0.173, 2.57, "Scaled from 60 atoms", va="center", color=BLUE, fontsize=10)
    left.plot(-0.192, 2.21, "o", ms=6, color=GREEN)
    left.text(-0.173, 2.21, "80 atoms", va="center", color=GREEN, fontsize=10)
    left.set_xlabel("Imaginary skew part at 900 Ry", labelpad=8)

    # Orthonormal coordinates preserve both norms and the angle exactly.
    x = np.linalg.norm(u)
    longitudinal = v @ u / x
    transverse = np.linalg.norm(v - longitudinal * u / x)
    plane = np.array([[x, 0], [longitudinal, transverse]])
    direction = np.linalg.svd(plane)[2][0]
    slope = direction[1] / direction[0]
    alpha = np.arctan2(transverse, longitudinal)
    right.set(xlim=(-0.015, 0.43), ylim=(-0.047, 0.175))
    right.set_aspect("equal", adjustable="box")
    right.set_axis_off()
    right.plot([0, 0.399], [0, 0.399 * slope], lw=1.2, color=GREY, ls=(0, (4, 3)))
    for point in plane:
        foot = (point @ direction) * direction
        right.plot([point[0], foot[0]], [point[1], foot[1]], color=RED, lw=1.2)
    right.text(0.319, 0.113, "Best common", fontsize=10, color=GREY)
    right.text(0.319, 0.096, "direction", fontsize=10, color=GREY)
    for p, color in zip(plane, (BLUE, GREEN)):
        right.annotate(
            "",
            p,
            (0, 0),
            arrowprops={"arrowstyle": "-|>", "color": color, "lw": 2, "shrinkB": 0},
        )
    t = np.linspace(0, alpha, 120)
    right.plot(0.088 * np.cos(t), 0.088 * np.sin(t), color=INK, lw=0.9)
    right.text(
        0.094,
        0.013,
        f"{np.degrees(alpha):.1f}°",
        fontsize=11,
        color=INK,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.1},
    )
    right.text(0.294, -0.024, r"60 atoms   $u$", color=BLUE, ha="center")
    right.text(
        longitudinal - 0.009, transverse + 0.01, r"80 atoms   $v$", color=GREEN, ha="right"
    )
    right.text(0.11, -0.041, "Red segments show residuals", color=RED, fontsize=10, ha="center")
    fig.savefig(OUT / "response.png", dpi=225, facecolor="white")


if __name__ == "__main__":
    plot()
