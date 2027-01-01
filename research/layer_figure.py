"""Calculated angular contrasts. Run with the optional dev dependencies."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from dipolar import unit
from layer_control import film_registry, registry
from layer_nmr import SCALE, kernel, scale, specimen

OUT = Path(__file__).resolve().parents[1] / "docs/figures"
INK = "#142e43"
RED = "#b3472b"
TEAL = "#007467"
GRAY = "#566d7c"
LINE = "#bdccd1"


def heading(fig, x, letter, title):
    fig.text(x, 0.923, letter, weight="bold", size=14)
    fig.text(x + 0.026, 0.923, title, size=13)


def axes(fig, left, width):
    ax = fig.add_axes([left, 0.212, width, 0.615])
    ax.axhline(0, color=LINE, lw=1, zorder=-2)
    return ax


def registry_figure():
    fig = plt.figure(figsize=(12.7, 3.98))
    heading(fig, 0.014, "a", "Successive plane pairs")
    heading(fig, 0.329, "b", "Shift by one atomic plane")
    heading(fig, 0.682, "c", "Opposite domains cancel")
    a = fig.add_axes([0.016, 0.205, 0.262, 0.652])
    a.set_aspect("equal")
    a.axis("off")
    for y in (-1, 1, 3):
        for z in (-1, 1, 3):
            for d in (-1, 1):
                for s in (-1, 1):
                    end = (y + d, z + d * s)
                    if not all(-0.1 <= t <= 2.1 for t in end):
                        continue
                    central = y == 1 and z == 1
                    color = TEAL if s == 1 else RED
                    a.plot(
                        [y, end[0]],
                        [z, end[1]],
                        c=color if central else LINE,
                        lw=3.1 if central else 0.9,
                        zorder=1,
                    )
                    if central:
                        a.scatter(*end, s=160, c="white", edgecolors=color, lw=2.2, zorder=3)
    a.scatter(1, 1, s=168, marker="s", c=INK, edgecolors="white", lw=1.5, zorder=4)
    for x, y, label, c in [
        (2.28, 2.1, "A₀", TEAL),
        (2.28, -0.04, "A₂", RED),
        (1.39, 1, "B₁", INK),
    ]:
        a.text(
            x,
            y,
            label,
            c=c,
            size=12,
            weight="medium",
            ha="left",
            va="center",
            bbox={"fc": "white", "pad": 1, "ec": "none"},
        )
    a.set(xlim=(-0.70, 2.79), ylim=(-0.68, 2.67))
    fig.text(0.147, 0.106, "View along [100]", ha="center", c=GRAY)
    fig.text(0.147, 0.043, "Bonds projected onto (100)", ha="center", size=10, c=GRAY)
    b = axes(fig, 0.377, 0.249)
    ns = np.arange(7, 18)
    values = np.array([float(registry(int(n)).value) * scale() for n in ns])
    even = ns % 2 == 0
    b.vlines(ns[even], -values[even], values[even], lw=0.95, color=LINE)
    b.scatter(ns[~even], values[~even], ec=INK, fc="white", s=27, zorder=3)
    for sign, colour, marker in ((1, TEAL, "o"), (-1, RED, "D")):
        b.scatter(ns[even], sign * values[even], s=42, marker=marker, color=colour, zorder=4)
    b.text(16.95, 0.8, "A first", ha="right", color=TEAL, size=10)
    b.text(16.95, -0.89, "B first", ha="right", color=RED, size=10)
    b.set(
        xlim=(6.55, 17.4),
        ylim=(-1.18, 1.18),
        xticks=[8, 10, 12, 14, 16],
        yticks=[-1, -0.5, 0, 0.5, 1],
        xlabel="Planes per isotope",
        ylabel=r"$B$  (kHz²)",
    )
    c = axes(fig, 0.734, 0.246)
    c.axvline(0.5, lw=0.9, ls=(0, (3, 3)), color=LINE)
    stack = specimen(12, True)
    y = float(film_registry(stack, -stack[0][0]).value) * unit(3.567, 10.705) * 1e-6
    c.plot([0, 1], [-values[5], values[5]], c=INK, lw=2.3)
    c.plot([0, 1], [-y, y], c=GRAY, lw=1.8, dashes=(3, 2))
    c.text(0.526, 0.543, "Film only", size=10.4, color=INK)
    c.text(0.612, -0.145, "On substrate", size=10.4, color=GRAY)
    c.scatter([0.5], [0], s=50, color=INK, ec="white", zorder=4)
    c.text(0.035, 0.59, "12 planes", color=GRAY, size=10.3)
    c.set(
        xlim=(0, 1),
        ylim=(-0.78, 0.78),
        yticks=[-0.6, -0.3, 0, 0.3, 0.6],
        xticks=[0, 0.25, 0.5, 0.75, 1],
        xticklabels=["0", "25", "50", "75", "100"],
        xlabel="A-first fraction (%)",
        ylabel=r"$B$  (kHz²)",
    )
    fig.savefig(OUT / "registry.png", dpi=185)
    plt.close(fig)


def layers():
    fig = plt.figure(figsize=(12, 3.88))
    heading(fig, 0.018, "a", "One crossing")
    heading(fig, 0.357, "b", "Equal sharp layers")
    heading(fig, 0.692, "c", "Mixing at each interface")
    k = kernel()
    a = axes(fig, 0.068, 0.236)
    q = np.linspace(0, 1, 1001)
    h = np.cos(np.pi * np.outer(q, np.arange(len(k.coeff)))) @ (
        np.array(k.coeff) / float(SCALE)
    )
    for mask, color in [(h >= 0, TEAL), (h < 0, RED)]:
        a.fill_between(q, 0, h, where=mask, color=color, alpha=0.105)
        a.plot(q, np.where(mask, h, np.nan), c=color, lw=2.2)
    a.scatter([662.5 / 2048], [0], color=INK, ec="white", s=48, zorder=4)
    a.annotate(
        r"$q_*/\pi\approx 0.3235$",
        (0.3235, 0),
        (0.031, 3.65),
        arrowprops={"arrowstyle": "-", "color": GRAY},
        size=11.5,
    )
    a.set(
        xlim=(0, 1),
        ylim=(-3.4, 8.35),
        xticks=[0, 0.25, 0.5, 0.75, 1],
        xticklabels=["0", "¼", "½", "¾", "1"],
        xlabel=r"Plane frequency  $q/\pi$",
        ylabel=r"Axial kernel  $K(q)$",
    )
    b = axes(fig, 0.41, 0.224)
    ns = np.arange(1, 17)
    raw = [float(k.stripe(int(n)).value) * scale() for n in ns]
    b.vlines(ns, 0, raw, color=LINE, lw=1.35)
    b.scatter(
        ns, raw, s=32, color=[TEAL if z > 0 else RED if z < 0 else INK for z in raw], zorder=3
    )
    b.set(
        xlim=(0.5, 16.5),
        ylim=(-0.115, 0.46),
        xticks=[2, 4, 6, 8, 10, 12, 14, 16],
        xlabel="Planes per isotope",
        ylabel=r"Axial contrast  $D$  (kHz²)",
    )
    b.text(3.24, 0.381, "2 planes", c=TEAL, size=10.5)
    b.annotate(
        "5 planes",
        (5, raw[4]),
        (7.7, 0.106),
        color=RED,
        arrowprops={"arrowstyle": "-", "color": GRAY},
        size=10.5,
    )
    c = axes(fig, 0.749, 0.23)
    alpha = np.linspace(0, 0.25, 101)
    for n, color in ((4, GRAY), (5, RED), (12, INK)):
        v = np.repeat([1.0, -1.0], n)
        w = np.roll(v, -1) + np.roll(v, 1) - 2 * v
        p = v + alpha[:, None] * w
        z = sum(s * np.mean(p * np.roll(p, j, axis=1), axis=1) for j, s in enumerate(k.coeff))
        z *= scale() / SCALE
        c.plot(alpha * 100, z, c=color, lw=2.1)
        c.text(25.9, z[-1], str(n), va="center", c=color, fontsize=10.2)
    c.set(
        xlim=(0, 30),
        ylim=(-0.113, -0.043),
        xticks=[0, 5, 10, 15, 20, 25],
        yticks=[-0.1, -0.08, -0.06],
        xlabel="Fraction from each neighbour (%)",
        ylabel=r"Axial contrast  $D$  (kHz²)",
    )
    fig.savefig(OUT / "layers.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update(
        {
            "mathtext.fontset": "stix",
            "font.size": 10.9,
            "axes.labelpad": 6,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.75,
            "axes.edgecolor": GRAY,
            "text.color": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.labelcolor": INK,
            "figure.facecolor": "white",
        }
    )
    registry_figure()
    layers()
