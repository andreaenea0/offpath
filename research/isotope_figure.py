"""Regenerate the isotope figure from the DFPT grid and the held-out wavevector."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from carbon import AB, BA, BASIS, SEEDS, angular, field, weighted
from dfpt import direct, read
from matplotlib.patches import Polygon

from offpath import Model
from offpath.diamond import operations
from offpath.weyl import locate

OUT = Path(__file__).resolve().parents[1] / "docs/figures/isotopes.png"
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


def color(q):
    return TEAL if q > 0 else RUST


def section(ax, h, nodes, probe):
    outline = np.array(
        [[-1, -0.5], [-0.5, -1], [0.5, -1], [1, -0.5], [1, 0.5], [0.5, 1], [-0.5, 1], [-1, 0.5]]
    )
    ax.add_patch(Polygon(outline, closed=True, ec=GRAY, fc="#f8fafb", lw=0.9))
    for angle in np.arange(4) * np.pi / 4:
        lim = 1 if abs(np.sin(angle) * np.cos(angle)) < 0.01 else 0.75 * 2**0.5
        dx, dy = lim * np.array([np.cos(angle), np.sin(angle)])
        ax.plot([-dx, dx], [-dy, dy], lw=0.7, c=PALE)
    ax.text(-0.06, 0.08, r"$\Gamma$", fontsize=14, ha="right")
    for x, y, label in [(1.1, 0, "X"), (0.75, 0.85, "K"), (0.5, 1.10, "W")]:
        ax.text(x, y, label, fontsize=10, ha="center", va="center")
    a, b = np.array([z.point for z in nodes])[:, 1:]
    u = np.array([a - 0.52 * (b - a), b + 0.52 * (b - a)])
    ax.plot(*u.T, c=INK, lw=1.5)
    for z in nodes:
        for op, _, _ in operations():
            t = op @ z.point
            if abs(t[0]) > 1e-6:
                continue
            root = locate(h, t, z.band, basis=BASIS)
            ax.scatter(
                *root.point[1:],
                s=42,
                fc=color(root.chirality),
                edgecolors="white",
                linewidth=0.65,
                zorder=4,
            )
    ax.scatter(*probe[1:], marker="*", s=92, fc=INK, edgecolors="white", lw=0.45, zorder=5)
    ax.annotate(
        r"$q_\ast$",
        probe[1:],
        (0.20, 1.04),
        fontsize=14,
        arrowprops={"arrowstyle": "-", "lw": 0.75, "color": INK},
    )
    ax.set(xlim=(-1.08, 1.19), ylim=(-1.04, 1.18), aspect="equal")
    ax.set_axis_off()
    for x, c, l in [(0.09, RUST, r"$C=-1$"), (0.55, TEAL, r"$C=+1$")]:
        ax.scatter(x, -0.103, transform=ax.transAxes, s=41, c=c, clip_on=False)
        ax.text(x + 0.055, -0.103, l, transform=ax.transAxes, va="center", fontsize=13)


def cut(ax, h, nodes):
    a, b = np.array([z.point for z in nodes])
    u = np.linspace(-0.52, 1.52, 613)
    f = np.sqrt(h.spectrum((a + u[:, None] * (b - a)) @ BASIS))
    for j in [1, 2, 3]:
        ax.plot(u, f[:, j], lw=1.8, color=INK)
        ax.text(1.59, f[-1, j], str(j + 1), fontsize=11, va="center")
    for x, z, t in zip((0, 1), nodes, [r"$-1$", r"$+1$"]):
        y = np.sqrt(z.eigenvalue)
        ax.axvline(x, color=PALE, lw=0.8, ls=(0, (3, 3)), zorder=-1)
        ax.scatter(x, y, s=72, fc=color(z.chirality), ec="white", zorder=4, lw=1)
        ax.annotate(
            t,
            (x, y),
            xytext=(0, 15),
            textcoords="offset points",
            ha="center",
            fontsize=14,
            color=color(z.chirality),
        )
    ax.set_xlim(u[0], u[-1])
    ax.set_xticks([0, 1], [r"$q_{23}$", r"$q_{34}$"], fontsize=14)
    ax.set_ylabel("Frequency (THz)", labelpad=5)
    ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(1))
    ax.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.5))


def orbits(ax, d):
    _, s = angular(weighted(d))
    transverse = np.array([0, s[3, 2], -s[3, 1]])
    plane = np.array([[1.0, 0, 0], transverse / np.linalg.norm(transverse)])
    time = np.linspace(0, 2 * np.pi, 401)
    for x, label in [(0, r"$A$"), (1.8, r"$B$")]:
        ax.text(x, 1.01, label, ha="center", fontsize=15)
    for order, y, c in [(AB, 0, TEAL), (BA, -1.92, RUST)]:
        h = weighted(d, order)
        v = np.linalg.eigh(h)[1][:, 3].reshape(2, 3)
        _, ell = angular(h)
        for j, m in enumerate(order):
            center = np.array([1.8 * j, y])
            xy = np.real(np.exp(-1j * time[:, None]) * (plane @ v[j])) + center
            ax.plot(*xy.T, color=c, lw=1.7)
            k = np.argmax(xy[:-1, 0])
            p = xy[k]
            arrow = xy[(k + 1) % 400] - xy[(k - 1) % 400]
            theta = np.degrees(np.arctan2(-arrow[0], arrow[1]))
            ax.scatter(*p, s=62 if m == 12 else 30, marker=(3, 0, theta), c=c, zorder=4)
            ax.text(
                center[0],
                y + (0 if m == 12 else 0.37),
                r"$^{12}$C" if m == 12 else r"$^{13}$C",
                ha="center",
                va="center",
                fontsize=13,
            )
        ax.text(
            3.42,
            y,
            f"{ell[3, 1]:+.3f}".replace("-", "−"),
            color=c,
            fontsize=13,
            ha="center",
            va="center",
        )
    ax.text(3.42, 1.01, r"$L_y/\hbar$", ha="center", fontsize=14)
    ax.set(xlim=(-0.87, 4.14), ylim=(-2.82, 1.35), aspect="equal")
    ax.set_axis_off()


def render():
    m = field("gp8")
    h = Model(m.r, weighted(m.c))
    nodes = [locate(h, SEEDS[b], b, basis=BASIS) for b in SEEDS]
    t, d = direct(read("tp"), "target")
    fig = plt.figure(figsize=(13.2, 4.15), facecolor="white")
    title(fig, 0.022, "a", "Weyl points near " + r"$q_x=0$")
    title(fig, 0.361, "b", "Through both cones")
    title(fig, 0.684, "c", "Motion at " + r"$q_\ast$")
    section(fig.add_axes([0.012, 0.151, 0.291, 0.704]), h, nodes, t)
    cut(fig.add_axes([0.380, 0.172, 0.226, 0.627]), h, nodes)
    orbits(fig.add_axes([0.673, 0.044, 0.32, 0.82]), d)
    fig.savefig(OUT, dpi=180, facecolor="white", metadata={"Software": "OffPath"})


if __name__ == "__main__":
    render()
