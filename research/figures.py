"""Editorial plates from computed frequencies, with no external artwork."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from offpath import Model, signed_frequency, square, symmetry_path
from offpath.cell import grid_order

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/figures"
INK = "#14253d"
BLUE = "#1b5485"
GREY = "#53677e"
WARM = "#bd3e23"
RULE = "#c2ced7"
cm = LinearSegmentedColormap.from_list(
    "frequency",
    [
        "#a8321e",
        "#e66136",
        "#ffb976",
        "#fff4d9",
        "#e9f1f0",
        "#bad6df",
        "#78aabe",
        "#437994",
        "#204564",
    ],
)
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "stix",
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.linewidth": 0.75,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "axes.unicode_minus": True,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)


def heading(fig, x, y, letter, text):
    fig.text(x, y, letter, fontweight="bold", fontsize=13.2, va="baseline", color=WARM)
    fig.text(x + 0.027, y, text, fontfamily="STIXGeneral", fontsize=19, va="baseline")


def limit(ax):
    ax.axhline(-0.5, color=WARM, ls=(0, (4, 3)), lw=1)
    ax.axhline(0, color=GREY, lw=0.7)
    ax.set_ylabel("Signed frequency  (THz)", labelpad=9, fontsize=11)


def plate(cache):
    record = json.loads((ROOT / "data/proofs/6340.json").read_text())
    with np.load(ROOT / "data/proofs/6340.npz") as a:
        m = Model(a["r"], a["c"])
    fig = plt.figure(figsize=(13.2, 6.6))
    heading(fig, 0.068, 0.931, "a", "Lowest branch along the symmetry path")
    ax = fig.add_axes([0.068, 0.578, 0.464, 0.305])
    for i, ((a, u), (b, v)) in enumerate(record["path"]):
        q = np.linspace(u, v, 181)
        t = np.linspace(i, i + 1, len(q))
        spectrum = signed_frequency(m.spectrum(q)[:, :3])
        ax.plot(t, spectrum[:, 1:], color="#a4bdce", lw=1.1, zorder=1)
        ax.plot(t, spectrum[:, 0], color=BLUE, lw=2.1, zorder=3)
    labels = ["Γ", "C|C₂", "Y₂", "Γ", "M₂", "D|D₂", "A", "Γ|L₂", "Γ", "V₂"]
    ax.set(
        xticks=range(10),
        xticklabels=labels,
        yticks=[0, 1, 2, 3, 4, 5],
        xlim=(0, 9),
        ylim=(-0.95, 5.25),
    )
    ax.grid(axis="x", c=RULE, linewidth=0.55)
    limit(ax)
    ax.annotate(
        "−0.5",
        xy=(9, -0.5),
        xytext=(4, 0),
        textcoords="offset points",
        va="center",
        color=WARM,
        fontsize=10,
    )
    heading(fig, 0.068, 0.411, "b", "Minimum by supercell index")
    ax = fig.add_axes([0.068, 0.121, 0.464, 0.232])
    a = np.arange(1, 13)
    b = [signed_frequency(min(m.lowest(np.array(list(grid_order(int(n)))) / n))) for n in a]
    limit(ax)
    for i, y in zip(a, b):
        color = BLUE if y >= -0.5 else WARM
        ax.plot([i, i], [0, y], lw=1.8, color=color)
        ax.scatter(i, y, s=52, c=color, zorder=4, edgecolor="white", linewidth=0.9)
    ax.set(
        xlim=(0.5, 12.5),
        ylim=(-1.36, 2.1),
        xticks=a,
        yticks=[-1, 0, 1, 2],
        xlabel="Primitive cells   $N$",
    )
    ax.annotate(
        "First crossing",
        xy=(7, b[6]),
        xytext=(8.25, 1.08),
        fontsize=12,
        color=WARM,
        arrowprops={
            "arrowstyle": "-",
            "color": WARM,
            "shrinkB": 7,
            "connectionstyle": "angle,angleA=180,angleB=73,rad=3",
        },
    )
    heading(fig, 0.62, 0.931, "c", r"Reciprocal section  $(h,h,\ell)$")
    ax = fig.add_axes([0.622, 0.171, 0.335, 0.712])
    if cache and cache.exists():
        with np.load(cache) as data:
            x, y, z = data["x"], data["y"], data["z"]
    else:
        x = np.linspace(-0.32, 0.32, 241)
        y = np.linspace(-0.48, 0.48, 301)
        xx, yy = np.meshgrid(x, y)
        q = np.stack((xx, xx, yy), axis=-1).reshape(-1, 3)
        a = m.lowest(q[: len(q) // 2 + 1])
        z = np.r_[a, a[-2::-1]].reshape(len(y), -1)
        if cache:
            np.savez(cache, x=x, y=y, z=z)
    f = signed_frequency(z)
    palette = LinearSegmentedColormap.from_list(
        "section",
        [
            (0, "#a12c23"),
            (0.105, "#eb6834"),
            (0.21, "#fff0c8"),
            (0.295, "#f7f6ec"),
            (0.55, "#a8cfdc"),
            (0.8, "#5186a5"),
            (1, "#1b385e"),
        ],
    )
    im = ax.contourf(x, y, f, levels=np.linspace(-1.1, 4.4, 145), cmap=palette)
    ax.contour(x, y, f, levels=np.arange(0, 4.5, 0.25), colors=INK, alpha=0.33, linewidths=0.55)
    ax.contour(x, y, z, levels=[-0.25], colors="#972d20", linewidths=1.5)
    ax.plot([-0.32, 0.32], [0.32, -0.32], color=INK, ls=(0, (4, 3)), lw=1.15)
    ax.plot([0, 0], [0, 0.48], color=INK, ls=(0, (4, 3)), lw=1.15)
    ax.plot([-0.32, 0], [0, 0], color=INK, ls=(0, (4, 3)), lw=1.15)
    ax.scatter([0], [0], s=28, c=INK)
    ax.text(0.013, 0.012, r"$\Gamma$", fontsize=14)
    ax.scatter(1 / 8, -1 / 4, c=INK, s=61, edgecolor="white", lw=1.45, zorder=5)
    ax.annotate(
        r"$(1,1,-2)/8$",
        xy=(1 / 8, -1 / 4),
        xytext=(-0.12, -0.33),
        color="white",
        fontsize=15,
        arrowprops={"arrowstyle": "-", "color": "white", "lw": 1.2, "shrinkB": 6},
    )
    ax.set(
        xlim=(-0.32, 0.32),
        ylim=(-0.48, 0.48),
        xticks=[-0.3, -0.15, 0, 0.15, 0.3],
        yticks=[-0.4, -0.2, 0, 0.2, 0.4],
    )
    ax.set_xticklabels(["−0.3", "−0.15", "0", "0.15", "0.3"])
    ax.set_yticklabels(["−0.4", "−0.2", "0", "0.2", "0.4"])
    ax.text(1.02, -0.051, r"$h$", transform=ax.transAxes, fontsize=16)
    ax.text(-0.06, 0.99, r"$\ell$", transform=ax.transAxes, fontsize=16)
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.622, 0.072, 0.288, 0.02]),
        orientation="horizontal",
        ticks=[-1, 0, 1, 2, 3, 4],
    )
    cb.outline.set_visible(False)
    fig.text(0.922, 0.075, "THz", fontsize=10)
    fig.savefig(OUT / "lithium.png", dpi=185, facecolor="white")


def twins():
    fig = plt.figure(figsize=(12, 3.8))
    x = np.linspace(-0.5, 0.5, 301)
    xx, yy = np.meshgrid(x, x)
    q = np.stack((xx, yy), axis=-1).reshape(-1, 2)
    for hidden, left in [(False, 0.048), (True, 0.375)]:
        m = square(hidden)
        heading(
            fig, left, 0.885, "b" if hidden else "a", "Hidden pockets" if hidden else "Control"
        )
        ax = fig.add_axes([left, 0.111, 0.252, 0.704])
        f = m.lowest(q).reshape(xx.shape)
        ax.contourf(x, x, f, levels=np.linspace(-0.2, 2, 67), cmap=cm, extend="both")
        ax.contour(
            x, x, f, levels=np.arange(0.21, 2, 0.2), colors=INK, linewidths=0.5, alpha=0.5
        )
        if hidden:
            ax.contour(x, x, f, levels=[0], colors=INK, linewidths=1.2)
        ax.plot([0, 0.5, 0.5, 0], [0, 0, 0.5, 0], lw=2.6, c="white")
        ax.plot([0, 0.5, 0.5, 0], [0, 0, 0.5, 0], lw=1.3, c=INK)
        ax.set(xticks=[-0.5, 0, 0.5], yticks=[-0.5, 0, 0.5], aspect="equal")
    heading(fig, 0.696, 0.885, "c", "Shared dispersion")
    ax = fig.add_axes([0.696, 0.16, 0.277, 0.617])
    for i, ((_, a), (_, b)) in enumerate(symmetry_path(m)):
        ax.plot(
            np.linspace(i, i + 1, 200), m.lowest(np.linspace(a, b, 200)), color=BLUE, lw=2.5
        )
    ax.set(
        xticks=[0, 1, 2, 3],
        xticklabels=["Γ", "X", "M", "Γ"],
        xlim=(0, 3),
        ylim=(0.7, 2.12),
        yticks=[1, 1.5, 2],
    )
    ax.grid(axis="x", c=RULE, linewidth=0.65)
    fig.savefig(OUT / "twins.png", dpi=170, facecolor="white")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--cache", type=Path, help="optional local cache of map values for layout work"
    )
    plate(parser.parse_args().cache)
    twins()
