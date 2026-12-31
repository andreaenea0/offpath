"""Vector plate with a rasterized analytic field. See research/planes.py."""

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

OUT = Path(__file__).resolve().parents[1] / "docs/figures"
INK = "#14283e"
BLUE = "#26577c"
GREEN = "#096f66"
GREY = "#536579"
RED = "#b6381b"


def gain(t, z):
    return 2 * np.sin(np.pi * t) ** 2 * np.sqrt(np.maximum(0, 1 - abs(np.cos(2 * np.pi * z))))


def mount(ax, origin, u, v, w):
    def point(a, b, c):
        return np.array(origin) + a * np.array(u) + b * np.array(v) + c * np.array(w)

    def draw(vertices, **kw):
        ax.plot(*np.array([point(*p) for p in vertices]).T, **kw)

    return point, draw


def draw():
    mpl.rcParams.update(
        {
            "mathtext.fontset": "stix",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "pdf.fonttype": 42,
            "font.family": "DejaVu Sans",
        }
    )
    fig = plt.figure(figsize=(11.6, 3.8), facecolor="white")
    a = fig.add_axes([0, 0, 1, 1], xlim=(0, 116), ylim=(0, 38))
    a.set_axis_off()

    def label(x, y, t, size=11, **kw):
        a.text(x, y, t, fontsize=size, **kw)

    for x, panel, title, subtitle in [
        (2.1, "a", "A cancelling interaction", "Opposite signs on each edge"),
        (33.4, "b", "Two measured planes", "The signal vanishes on both"),
        (70.6, "c", "The optimal measurement", r"Minimum gain along $h=k$"),
    ]:
        label(x, 33.8, panel, 13, color=RED, weight="bold")
        label(x + 2.55, 33.8, title, 17.4, fontfamily="STIXGeneral")
        label(x + 0.1, 30.5, subtitle, 10.45, color=GREY)
    p, line = mount(a, [12.2, 8.7], [12.2, 3.7], [-6.3, 6.6], [0, 9.3])
    for z, col, style in [(1, "#a6b8bf", (0, (3, 3))), (0, INK, "solid")]:
        line(
            [(0, 0, z), (1, 0, z), (1, 1, z), (0, 1, z), (0, 0, z)],
            color=col,
            lw=1.05,
            ls=style,
        )
    for x, y in np.ndindex(2, 2):
        line([(x, y, 0), (x, y, 1)], color="#a6b8bf", lw=0.9, ls=(0, (3, 3)))
        u, v = p(x, y, 0)
        a.scatter(u, v, c=GREEN if x == y else RED, s=265, zorder=3)
        label(
            u,
            v - 0.03,
            "+" if x == y else "−",
            14,
            ha="center",
            va="center",
            color="white",
            zorder=4,
        )
        a.scatter(*p(x, y, 1), c="white", edgecolor=GREY, s=32, lw=1, zorder=3)
    label(18.9, 7.9, r"$\mathbf{a}_1$", 14)
    label(6.6, 10.1, r"$\mathbf{a}_2$", 14)
    label(25.6, 16.3, r"$\mathbf{a}_3$", 14)
    label(15.8, 2.1, r"$(1-e^{2\pi i h})(1-e^{2\pi i k})$", 15, ha="center")
    p, line = mount(a, [48.7, 14.4], [14.5, -4.8], [-12.4, -5.7], [0, 14.0])
    for j, col, t in [(0, BLUE, r"$k=0$"), (1, GREEN, r"$h=0$")]:

        def face(x, z, idx=j):
            return (x, 0, z) if idx == 0 else (0, x, z)

        corners = [face(x, z) for x, z in [(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)]]
        a.fill(*np.array([p(*r) for r in corners]).T, color=col, alpha=0.112)
        for t0 in [0.25, 0.5, 0.75]:
            for pts in [[face(t0, 0), face(t0, 1)], [face(0, t0), face(1, t0)]]:
                line(pts, color=col, lw=0.5, alpha=0.42)
        line(corners, color=col, lw=1.1)
        label(
            *p(*face(0.53, 0.82)),
            t,
            13,
            color=col,
            ha="center",
            va="center",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.3, "alpha": 0.86},
        )
    for z in [0, 1]:
        line([(1, 0, z), (1, 1, z), (0, 1, z)], color="#8c9da7", lw=0.88, ls=(0, (3.2, 3)))
    line([(1, 1, 0), (1, 1, 1)], color="#8c9da7", lw=0.88, ls=(0, (3.2, 3)))
    line([(0, 0.5, 0.5), (0.5, 0.5, 0.5), (0.5, 0, 0.5)], ls=":", color=RED, lw=1.1)
    line([(0.5, 0.5, 0.5), (0.5, 0.5, 0)], ls=":", color=RED, lw=1.1)
    a.scatter(*p(0.5, 0.5, 0.5), s=100, color=RED, edgecolor="white", lw=1.2, zorder=5)
    label(51.5, 15.8, r"$q_4$", 16, color=RED)
    label(64.3, 9.1, r"$h$", 14)
    label(34.15, 8.2, r"$k$", 14)
    label(47.25, 28.3, r"$\ell$", 13)
    label(49.6, 1.9, r"$q_4=(1/2,\,1/2,\,1/4)$", 15, ha="center")
    ax = fig.add_axes([0.653, 0.205, 0.28, 0.508])
    t, z = np.meshgrid(np.linspace(0, 1, 901), np.linspace(0, 0.5, 451))
    field = gain(t, z)
    cmap = LinearSegmentedColormap.from_list(
        "gain", ["#f2f5f6", "#c0e0df", "#69b5ad", "#237d83", "#164a68", "#10263e"]
    )
    im = ax.imshow(
        field, origin="lower", extent=[0, 1, 0, 0.5], aspect="auto", cmap=cmap, vmin=0, vmax=2
    )
    ax.contour(
        t, z, field, levels=[0.25, 0.5, 1, 1.5], colors="white", linewidths=0.78, alpha=0.95
    )
    ax.scatter(0.5, 0.25, s=82, c=RED, edgecolor="white", lw=1.3, zorder=4)
    ax.set_xticks(np.arange(5) / 4, ["0", "¼", "½", "¾", "1"])
    ax.set_yticks([0, 0.25, 0.5], ["0", "¼", "½"])
    for side in ax.spines.values():
        side.set_color("#92a5b1")
    ax.tick_params(length=3, width=0.7, pad=4)
    ax.set_xlabel(r"$h=k$", size=14, labelpad=1)
    ax.set_ylabel(r"$\ell$", size=15, rotation=0, labelpad=10)
    cb = fig.colorbar(
        im, cax=fig.add_axes([0.946, 0.205, 0.010, 0.508]), ticks=[0, 0.5, 1, 1.5, 2]
    )
    cb.ax.tick_params(length=2.5, width=0.7, pad=4, labelsize=10)
    cb.outline.set_visible(False)
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1798675200")
    for ext in ["pdf", "png"]:
        fig.savefig(OUT / f"planes.{ext}", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    draw()
