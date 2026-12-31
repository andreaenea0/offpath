"""Rebuild the LiAlSi2O6 plate and the offline interactive cross-section."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from figures import BLUE, GREY, INK, OUT, ROOT, RULE, WARM, heading
from identify import PLANES
from matplotlib import patheffects as pe
from matplotlib.colors import LinearSegmentedColormap

from offpath import Model, signed_frequency
from offpath.aliasing import PathLift

DIRECTION = np.array([1, 1, -2])
DELTA = 0.8
COLOR = "#147668"


def data(cache):
    with np.load(ROOT / "data/proofs/6340.npz", allow_pickle=False) as archive:
        model = Model(archive["r"], archive["c"])
    lift = PathLift(PLANES, DIRECTION, 7)
    t = np.unique(np.r_[np.linspace(0, 0.2, 501), 1 / 7, 1 / 8])
    q = t[:, None] * DIRECTION
    f = model.lowest(q)
    g = lift.gain(q)
    section = {
        "points": np.c_[t, f, g].round(12).tolist(),
        "seven": int(np.where(t == 1 / 7)[0][0]),
        "eight": int(np.where(t == 1 / 8)[0][0]),
    }
    (ROOT / "docs/section.js").write_text(
        "const sectionData = " + json.dumps(section, separators=(",", ":")) + ";\n"
    )
    x = np.linspace(-0.025, 0.245, 196)
    y = np.linspace(-0.423, 0.025, 231)
    xx, yy = np.meshgrid(x, y)
    qs = np.stack((xx, xx, yy), axis=-1)
    if cache and cache.exists():
        z = np.load(cache)
    else:
        z = model.lowest(qs.reshape(-1, 3)).reshape(xx.shape)
        if cache:
            np.save(cache, z)
    return (x, y, z, z + DELTA * lift.gain(qs)), (t, f, f + DELTA * g)


def plate(maps, line):
    fig = plt.figure(figsize=(13.5, 5.25))
    x, y, a, b = maps
    palette = LinearSegmentedColormap.from_list(
        "dispersion",
        [
            (0, "#922f1c"),
            (0.128, "#df622f"),
            (0.22, "#ffbe73"),
            (0.30, "#fff4d9"),
            (0.40, "#e8f1ef"),
            (0.66, "#9cc7d8"),
            (0.85, "#5489a8"),
            (1, "#193e67"),
        ],
    )
    for i, (z, title, letter, left) in enumerate(
        [(a, "Original fit", "a", 0.061), (b, "Alternative model", "b", 0.334)]
    ):
        heading(fig, left, 0.914, letter, title)
        ax = fig.add_axes([left, 0.217, 0.227, 0.623])
        im = ax.contourf(
            x,
            y,
            signed_frequency(z),
            levels=np.linspace(-1.125, 2.625, 151),
            extend="both",
            cmap=palette,
        )
        ax.contour(
            x,
            y,
            signed_frequency(z),
            levels=np.arange(-1, 2.65, 0.25),
            linewidths=0.55,
            colors=INK,
            alpha=0.33,
        )
        ax.contour(x, y, z, levels=[-0.25], colors="#972d20", linewidths=1.5)
        ax.plot([0, 0.21], [0, -0.42], color=INK, ls=(0, (4, 3)), lw=1)
        ax.text(0.009, -0.009, r"$\Gamma$", fontsize=14)
        ax.scatter(0, 0, s=16, c=INK)
        for k, pos in [(7, (0.188, -0.26)), (8, (0.064, -0.292))]:
            h = 1 / k
            ax.annotate(
                f"$q_{k}$",
                xy=(h, -2 * h),
                xytext=pos,
                fontsize=18,
                color=INK,
                va="center",
                path_effects=[pe.withStroke(linewidth=2.7, foreground="#ffffffbb")],
                arrowprops={"arrowstyle": "-", "lw": 0.95, "color": INK, "shrinkB": 6},
            )
            ax.scatter(
                h,
                -2 * h,
                c=INK if k == 8 or not i else "white",
                s=62,
                edgecolors="white" if k == 8 or not i else INK,
                lw=1.65,
                zorder=6,
            )
        ax.set(
            xticks=[0, 0.1, 0.2],
            xticklabels=["0", "0.1", "0.2"],
            yticks=[0, -0.1, -0.2, -0.3, -0.4],
            xlim=(x[0], x[-1]),
            ylim=(y[0], y[-1]),
        )
        ax.text(1, -0.071, r"$h$", transform=ax.transAxes, fontsize=16)
        ax.text(-0.06, 0.997, r"$\ell$", transform=ax.transAxes, fontsize=16)
        if i:
            ax.set_yticklabels([])
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.059, 0.078, 0.426, 0.025]),
        orientation="horizontal",
        ticks=[-1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5],
        extendfrac=0.02,
    )
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=10, length=2)
    fig.text(0.497, 0.077, "THz", fontsize=11, color=GREY)
    heading(fig, 0.636, 0.914, "c", "Through the pocket")
    ax = fig.add_axes([0.636, 0.217, 0.342, 0.623])
    t, u, v = line
    ax.axhline(0, color=RULE, lw=1)
    ax.axhline(-0.5, color=WARM, lw=1.25, ls=(0, (4, 3)))
    ax.text(0.004, -0.605, "−0.5 THz", fontsize=11, color=WARM)
    ax.fill_between(t, signed_frequency(u), signed_frequency(v), color="#ebf3f2")
    for k in (8, 7):
        ax.axvline(1 / k, color=GREY, alpha=0.48, lw=0.8, ls=(0, (2, 2)))
        ax.text(1 / k, 0.691, f"$q_{k}$", fontsize=16, ha="center")
    for z, col, label in [(u, BLUE, "Original"), (v, COLOR, "Alternative")]:
        ax.plot(t, signed_frequency(z), lw=2.35, label=label, color=col)
        for k in (7, 8):
            ind = np.where(t == 1 / k)[0][0]
            ax.scatter(
                t[ind],
                signed_frequency(z[ind]),
                s=60,
                zorder=5,
                c=col,
                edgecolors="white",
                lw=1.25,
            )
    ax.set(
        xlim=(0, 0.192),
        ylim=(-1.22, 0.93),
        xticks=[0, 0.05, 0.1, 0.15],
        yticks=[-1, -0.5, 0, 0.5],
    )
    ax.text(0.004, 0.725, "Signed frequency  (THz)", color=GREY, fontsize=11)
    ax.text(0.065, -1.132, "Original", color=BLUE, fontsize=11.5)
    ax.text(0.058, -0.626, "Alternative", color=COLOR, fontsize=11.5)
    ax.text(
        0.5,
        -0.232,
        r"$\mathbf{q}=t\,(1,1,-2)$",
        fontsize=16,
        ha="center",
        transform=ax.transAxes,
    )
    ax.text(1, -0.071, r"$t$", fontsize=16, transform=ax.transAxes)
    fig.savefig(OUT / "ambiguity.png", dpi=185, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="local .npy cache for layout iterations")
    plate(*data(parser.parse_args().cache))
