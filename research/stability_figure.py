"""Figures for the two stability results. Inputs are the certified Si32 model and Gram."""

import json
import lzma
from itertools import combinations, pairwise
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from onset import TESTS
from stability import DATA, FILES

from offpath import from_phonopy, load_phonopy
from offpath.diamond import FCC
from offpath.mirrors import response
from offpath.stability import Hessian

INK, OCEAN, COPPER, TEXT, HAIR = "#162e44", "#006c70", "#b33c1c", "#3e5567", "#ced9df"
OUT = Path(__file__).resolve().parents[1] / "docs/figures"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "stix",
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": TEXT,
        "ytick.color": TEXT,
        "axes.edgecolor": TEXT,
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.linewidth": 0.8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "axes.labelsize": 12,
    }
)


def panel(fig, x, label, title):
    fig.text(x, 0.903, label, weight="bold", fontsize=15)
    fig.text(x + 0.024, 0.903, title, fontsize=15, fontfamily="DejaVu Serif")


def path(ax, model):
    anchors = np.array(
        [
            [0, 0, 0],
            [0, 1, 0],
            [0.25, 1, 0.25],
            [0.75, 0.75, 0],
            [0, 0, 0],
            [0.5, 0.5, 0.5],
            [1, 0.5, 0],
            [1, 0, 0],
        ]
    )
    x = 0
    ticks = [x]
    for i, (a, b) in enumerate(pairwise(anchors)):
        if i == 2:
            continue
        t = np.linspace(a, b, 120)
        q = t @ FCC / 2
        np.testing.assert_allclose(response(q), 0, atol=1e-22)
        xs = x + np.linspace(0, np.linalg.norm(a - b), len(q))
        y = model.spectrum(q)
        ax.plot(xs, y, color=OCEAN, lw=1.5)
        ax.plot(xs, y - 30 * response(q)[:, None], color=INK, ls=(0, (2, 2)), lw=1)
        x = xs[-1]
        ticks.append(x)
    ax.set_xticks(ticks, ["Γ", "X", "U|K", "Γ", "L", "W", "X"])
    ax.set(xlim=(0, x), ylim=(0, 260), ylabel="Squared frequency  (THz²)")
    ax.set_yticks([0, 60, 120, 180, 240])
    ax.grid(axis="x", lw=0.8, color=HAIR)
    ax.text(
        0.5,
        -0.215,
        "Six branches, both models",
        transform=ax.transAxes,
        ha="center",
        color=TEXT,
    )


def cut(ax, model, z):
    u = np.linspace(0, z[1], 501)
    q = np.column_stack((u, np.full_like(u, z[1]), np.full_like(u, z[2]))) @ FCC / 2
    y = model.spectrum(q)[:, 0]
    f = response(q)
    ax.axhline(0, color=TEXT, lw=0.8)
    ax.fill_between(u, 0, y - 30 * f, where=y - 30 * f < 0, color="#fae2d5", interpolate=True)
    for strength, color, dash in [
        (0, OCEAN, "-"),
        (float(TESTS["si32"][1]), TEXT, (0, (3, 2))),
        (30, COPPER, "-"),
    ]:
        ax.plot(
            u,
            y - strength * f,
            color=color,
            lw=2 if strength != float(TESTS["si32"][1]) else 1.4,
            ls=dash,
        )
    ax.plot(z[0], 0, "o", mec="white", mew=1.2, color=INK, ms=7)
    ax.text(0.19, 25.5, "Reference", color=OCEAN, ha="center")
    ax.text(0.166, 4.2, "Onset", color=TEXT, ha="center")
    ax.text(0.165, -18, "Unstable", color=COPPER, ha="center")
    ax.set(ylim=(-32, 32), xlim=(0, u[-1]), xlabel=r"$t_1$", ylabel="Lowest eigenvalue  (THz²)")
    ax.set_xticks([0, 0.1, 0.2, 0.3])
    ax.set_yticks([-30, -15, 0, 15, 30])


def plane(ax, model, z):
    a = np.linspace(0, z[2], 220)
    x, y = np.meshgrid(a, a)
    q = np.stack((x, y, np.full_like(x, z[2])), axis=-1) @ FCC / 2
    d = model.spectrum(q.reshape(-1, 3))[:, 0].reshape(x.shape) - 30 * response(q)
    cmap = LinearSegmentedColormap.from_list(
        "stability", ["#9c301d", "#ed8861", "#fff3df", "#d4e7e5", "#67aaa9", "#185365"]
    )
    ax.contourf(x, y, d, levels=np.arange(-32, 49, 1), cmap=cmap, extend="both")
    ax.contour(
        x,
        y,
        d,
        levels=[-20, -10, 10, 20, 30, 40],
        colors=INK,
        linewidths=0.5,
        alpha=0.42,
        linestyles="solid",
    )
    ax.contour(x, y, d, levels=[0], colors=COPPER, linewidths=1.45)
    ax.plot([0, z[2]], [0, z[2]], color="white", lw=1.4)
    ax.plot([0, z[1]], [z[1], z[1]], color=INK, ls=(0, (4, 2)), lw=1.5)
    ax.plot(*z[:2], "o", ms=7, mec="white", mew=1.2, color=INK)
    ax.text(0.376, 0.152, r"$\lambda < 0$", color=INK, ha="center", fontsize=13)
    ax.set(
        xticks=[0, 0.2, 0.4, 0.6], yticks=[0, 0.2, 0.4, 0.6], xlabel=r"$t_1$", ylabel=r"$t_2$"
    )
    ax.set_aspect("equal")


def twins(h):
    fig = plt.figure(figsize=(13, 4.05))
    model = h.model()
    z = np.array(TESTS["si32"][2]) / 1e6
    panel(fig, 0.02, "a", "Standard Si path")
    panel(fig, 0.385, "b", "Reciprocal section")
    panel(fig, 0.703, "c", "Across the pocket")
    path(fig.add_axes([0.071, 0.20, 0.267, 0.61]), model)
    plane(fig.add_axes([0.389, 0.20, 0.232, 0.61]), model, z)
    cut(fig.add_axes([0.742, 0.20, 0.232, 0.61]), model, z)
    fig.savefig(OUT / "instability.png", dpi=185, facecolor="white")
    plt.close(fig)


def robustness(h):
    fig = plt.figure(figsize=(12, 3.8))
    panel(fig, 0.024, "a", "Local energy")
    panel(fig, 0.34, "b", "Exact stability region")
    panel(fig, 0.698, "c", "Modes at the corner")
    ax = fig.add_axes([0.01, 0.087, 0.29, 0.74])
    with lzma.open(DATA / "si32-joint.json.xz") as f:
        p = np.array(json.load(f)["sites"])
    u, v = np.deg2rad([28, 19])
    basis = np.array(
        [
            [np.cos(u), 0, -np.sin(u)],
            [-np.sin(v) * np.sin(u), np.cos(v), -np.sin(v) * np.cos(u)],
            [np.sin(u) * np.cos(v), np.sin(v), np.cos(u) * np.cos(v)],
        ]
    )
    r = p @ basis.T
    for i, j in combinations(range(len(p)), 2):
        if (p[i] - p[j]) @ (p[i] - p[j]) == 3:
            ax.plot(*r[[i, j], :2].T, color="#849ca8", lw=1.65, zorder=-2)
    for i in np.argsort(r[:, 2]):
        ax.scatter(*r[i, :2], s=63 + 5 * r[i, 2], c=[INK, OCEAN][p[i, 0] % 2], ec="white", lw=1)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.text(0.155, 0.045, "30 atoms   ·   90 coordinates", ha="center", color=TEXT)

    v = h.vertices()
    u, b = float(v["L"][0]), float(v["X"][1])
    s, t = map(float, v["joint"])
    ax = fig.add_axes([0.39, 0.21, 0.24, 0.585])
    ax.fill([0, 0, s, u], [0, b, t, 0], color="#d6eae7")
    ax.plot([0, s], [b, t], c=COPPER, lw=2.5)
    ax.plot([s, u], [t, 0], c=OCEAN, lw=2.5)
    ax.plot(s, t, "o", mec="white", mew=1.2, c=INK)
    ax.text(0.015, 0.077, "X", color=COPPER, ha="center", weight="bold")
    ax.text(0.145, 0.037, "L", color=OCEAN, weight="bold")
    ax.text(0.066, 0.015, "Stable", color=OCEAN, ha="center")
    ax.text(0.182, 0.06, "Unstable", color=TEXT, ha="center")
    ax.set(
        xlim=(0, 0.235), ylim=(0, 0.085), xlabel=r"$\alpha$  (THz²)", ylabel=r"$\beta$  (THz²)"
    )
    ax.set_xticks([0, 0.05, 0.1, 0.15, 0.2])
    ax.set_yticks([0, 0.02, 0.04, 0.06, 0.08])

    ax = fig.add_axes([0.732, 0.21, 0.241, 0.585])
    a = np.array([[0, 0, 0], [0.5, 0.5, 0.5], [1, 0.5, 0], [1, 0, 0], [0, 0, 0]])
    x = 0
    ticks = [0]
    for i, j in pairwise(a):
        q = np.linspace(i, j, 180) @ FCC / 2
        from offpath.stability import BONDS

        f = 2 - 2 * np.cos(2 * np.pi * q @ BONDS.T)
        y = h.model().spectrum(q)[:, 0]
        xs = x + np.linspace(0, np.linalg.norm(i - j), len(q))
        ax.plot(xs, y, color="#899dad", lw=1.6)
        ax.plot(xs, y - s * (f**2).sum(1) - t * f.sum(1) ** 2, color=INK, lw=2.2)
        x = xs[-1]
        ticks.append(x)
    ax.set(xlim=(0, x), ylim=(-1.5, 42), ylabel="Lowest eigenvalue  (THz²)")
    ax.set_xticks(ticks, ["Γ", "L", "W", "X", "Γ"])
    ax.grid(axis="x", color=HAIR, lw=0.65)
    ax.scatter(
        [ticks[1], ticks[3]], [0, 0], s=44, color=[OCEAN, COPPER], zorder=4, edgecolors="white"
    )
    ax.text(
        0.5,
        -0.245,
        "Reference and critical model",
        ha="center",
        transform=ax.transAxes,
        color=TEXT,
    )
    fig.savefig(OUT / "robustness.png", dpi=185, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    h = Hessian.from_model(from_phonopy(load_phonopy(FILES["si32"])))
    twins(h)
    robustness(h)
