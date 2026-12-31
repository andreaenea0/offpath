"""Plot the basin boundary, reciprocal aperture and the two thermal controls."""

import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from order_figure import GRAY, INK, RUST, TEAL

from offpath.recoil import compact

ROOT = Path(__file__).resolve().parents[1]


def basins(ax):
    x, z = np.meshgrid(np.linspace(-0.125, 0.375, 500), np.linspace(-0.24, 0.49, 601))
    u, v = 2 * np.pi * x, 2 * np.pi * z
    p = np.cos(u) ** 2 * np.cos(v) - np.sin(u) ** 2 * np.sin(v)
    colors = mpl.colors.LinearSegmentedColormap.from_list(
        "signed", ["#d98257", "#f5dac7", "#fdfdfd", "#c0e0dd", "#359c95"]
    )
    ax.pcolormesh(x, z, p, cmap=colors, vmin=-1, vmax=1, shading="auto")
    ax.contour(
        x, z, p, np.linspace(-0.9, 0.9, 13), colors="white", linewidths=0.55, linestyles="solid"
    )
    ax.contour(x, z, p, [0], colors=INK, linewidths=1.25)
    ax.plot([0, 0.25], [0, 0.25], c=GRAY, lw=1, ls=(0, (3, 3)))
    for point, label, color in [(0, "A", TEAL), (0.25, "B", RUST)]:
        ax.scatter(point, point, s=95, color=color, edgecolor="white", zorder=4)
        ax.text(
            point - 0.026,
            point + 0.047,
            label,
            color=INK,
            weight="bold",
            ha="center",
            fontsize=12,
        )
    ax.set(
        aspect=1 / np.sqrt(2),
        xticks=[0, 0.125, 0.25],
        yticks=[0, 0.125, 0.25, 0.375],
        xlabel=r"$x/a=y/a$",
        ylabel=r"$z/a$",
        xlim=(-0.125, 0.375),
        ylim=(-0.24, 0.49),
    )
    ax.set_xticklabels(["0", "⅛", "¼"])
    ax.set_yticklabels(["0", "⅛", "¼", "⅜"])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)


def aperture(ax):
    rule = compact()
    t = np.linspace(0, np.pi / 2, 300)
    for radius, color in [(48, RUST), (43, TEAL)]:
        ax.plot(
            np.sqrt(3 * radius) * np.cos(t),
            np.sqrt(radius) * np.sin(t),
            c=color,
            lw=1,
            alpha=0.72,
        )
    for row, color, marker, label in [
        (rule.p, TEAL, "o", "Estimate"),
        (rule.v, RUST, "s", "Error bound"),
    ]:
        g = rule.g[(row != 0) & (np.sum(rule.g**2, axis=1) != 0)]
        order = abs(g.sum(axis=1))
        r2 = np.sum(g**2, axis=1)
        n, length = np.unique(np.array([order, r2]), axis=1)
        ax.scatter(
            n,
            np.sqrt(length - n * n / 3),
            c=color,
            s=29,
            marker=marker,
            label=label,
            edgecolors="white",
            linewidths=0.55,
            zorder=3,
        )
    for label, point, offset in [
        ("533", (11, np.sqrt(8 / 3)), (11.9, 3.8)),
        ("444", (12, 0), (9.0, 1.08)),
    ]:
        ax.annotate(
            label,
            point,
            xytext=offset,
            ha="center",
            fontsize=10,
            color=INK,
            arrowprops={"arrowstyle": "-", "lw": 0.85, "color": GRAY, "shrinkB": 4},
        )
    ax.set(
        xlim=(-0.65, 13.2),
        ylim=(-0.38, 7.15),
        xlabel=r"Diagonal order  $|h+k+l|$",
        ylabel=r"Transverse length  $|g_\perp|$",
        xticks=[0, 3, 6, 9, 12],
        yticks=[0, 2, 4, 6],
    )
    ax.legend(
        loc="upper right",
        bbox_to_anchor=(1.04, 1.04),
        frameon=False,
        fontsize=9.5,
        handletextpad=0.1,
        borderaxespad=0,
    )


def thermal(ax):
    with (ROOT / "data/carbon/recoil.csv").open() as f:
        rows = {(r["model"], int(r["temperature_K"]), r["rule"]): r for r in csv.DictReader(f)}
    truth = 1000 / 256
    ax.axvline(0, color=INK, lw=0.85)
    ax.axvline(truth, color=GRAY, lw=1, ls=(0, (3, 3)))
    ax.text(truth + 1.4, 4.02, r"$1/256$", color=GRAY, fontsize=11, va="center")
    for temp, start in [(300, 3.35), (1200, 0.65)]:
        ax.text(-15, start + 0.65, f"{temp:,} K", color=INK, fontsize=11, weight="medium")
        for i, name in enumerate(("gp8", "mp-66")):
            for tag, color, offset, label in (
                ("compact", TEAL, 0.13, "93 pairs"),
                ("local", RUST, -0.13, "56 pairs"),
            ):
                r = rows[(name, temp, tag)]
                left, right, mid = [
                    1000 * float(r[key]) for key in ("lower", "upper", "center")
                ]
                y = start - i * 0.94 + offset
                ax.plot(
                    [left, right],
                    [y, y],
                    color=color,
                    lw=1.65,
                    marker="|",
                    ms=6,
                    mew=1.2,
                    label=label if temp == 300 and i == 0 else None,
                )
                ax.scatter(
                    mid, y, s=19, color=color, edgecolor="white", linewidths=0.55, zorder=3
                )
    ax.set(
        yticks=[3.35, 2.41, 0.65, -0.29],
        yticklabels=["PBE", "Phonix"] * 2,
        xticks=[-10, 0, 10, 20],
        xlim=(-15.4, 22.5),
        ylim=(-0.87, 4.38),
        xlabel=r"Light-fraction difference  $\eta$  ($10^{-3}$)",
    )
    ax.legend(
        loc="upper right",
        bbox_to_anchor=(1.03, 0.92),
        frameon=False,
        fontsize=9.4,
        handletextpad=0.45,
        handlelength=1.25,
        borderaxespad=0,
    )
    ax.tick_params(axis="y", length=0, pad=6, labelsize=10)
    ax.spines["left"].set_visible(False)


def main():
    fig, axes = plt.subplots(
        1, 3, figsize=(12.7, 4.05), gridspec_kw={"width_ratios": [0.91, 1, 1.07]}
    )
    fig.subplots_adjust(left=0.052, right=0.987, bottom=0.2, top=0.81, wspace=0.445)
    basins(axes[0])
    aperture(axes[1])
    thermal(axes[2])
    for ax, letter, title in zip(
        axes,
        "abc",
        ["Diamond basins", "Fourier support", "Order at finite temperature"],
        strict=True,
    ):
        x = ax.get_position().x0
        fig.text(x - 0.032, 0.91, letter, weight="bold", fontsize=14)
        fig.text(x, 0.91, title, fontsize=13.2, weight="medium")
    fig.savefig(ROOT / "docs/figures/recoil.png", dpi=210, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
