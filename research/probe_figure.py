"""Plot unsymmetrized central differences and the translation diagnostic."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from probe import ARCHIVE, SETS, SOURCE, channel, load_phonopy, parse

OUT = Path(__file__).resolve().parents[1] / "docs/figures"
INK = "#14283e"
BLUE = "#26577c"
GREEN = "#096f66"
GREY = "#536579"
RED = "#b6381b"


def draw():
    ph = load_phonopy(SOURCE)
    scale = ph.unit_conversion_factor**2 / ph.primitive.masses[8]
    mpl.rcParams.update(
        {
            "mathtext.fontset": "stix",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.8))
    fig.subplots_adjust(left=0.085, right=0.97, bottom=0.2, top=0.75, wspace=0.31)
    for ax, letter, title, unit in zip(
        axes,
        ["a", "b"],
        ["A response fixed to zero in the archive", "Sensitivity to the integration grid"],
        [
            r"Imaginary part of the site block  (THz$^2$)",
            "Relative summed force derivative  (%)",
        ],
    ):
        ax.text(
            -0.11,
            1.27,
            letter,
            fontweight="bold",
            color=RED,
            fontsize=13,
            transform=ax.transAxes,
        )
        ax.text(
            -0.035, 1.27, title, fontsize=17, fontfamily="STIXGeneral", transform=ax.transAxes
        )
        ax.text(-0.035, 1.12, unit, fontsize=10, color=GREY, transform=ax.transAxes)
        ax.set_xlim(345, 955)
        ax.set_xticks([400, 600, 900])
        ax.set_xlabel("Grid cutoff  (Ry)", labelpad=6)
        ax.grid(axis="y", color="#d6e0e5", lw=0.7)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
    a, b = axes
    a.set_ylim(-0.014, 0.36)
    a.set_yticks([0, 0.1, 0.2, 0.3])
    a.axhline(0, color=INK, lw=0.9)
    a.text(880, 0.011, "archive", color=INK, ha="right", fontsize=10)
    b.set_yscale("log")
    b.set_ylim(0.4, 80)
    b.set_yticks([0.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
    b.minorticks_off()
    for i, (label, color, marker) in enumerate(
        zip(["x", "y", "z"], [BLUE, GREEN, RED], ["s", "o", "^"])
    ):
        x, p, d = [], [], []
        for cutoff, step, axes_count in SETS:
            if i >= axes_count or step != 10:
                continue
            plus, minus = [
                parse((ARCHIVE / f"{cutoff}_{i}_{s * step}.txt").read_text()) for s in [1, -1]
            ]
            raw, local = channel(plus, minus, step / 1000)
            x.append(cutoff)
            p.append(local[2].imag * scale)
            d.append(100 * np.linalg.norm(raw.sum(0)) / np.linalg.norm(raw))
        if i < 2:
            a.plot(x, p, color=color, marker=marker, ms=6, lw=1.5)
            a.text(
                635,
                p[1] - 0.043 if i == 1 else p[1] + 0.022,
                r"$\mathrm{Im}\ D_{z" + label + r"}$",
                color=color,
                fontsize=14,
            )
        b.plot(x, d, color=color, marker=marker, ms=6, lw=1.5, label=label)
    b.legend(
        loc="upper right",
        title="Displacement",
        frameon=False,
        ncol=3,
        handlelength=1.3,
        columnspacing=1.3,
        handletextpad=0.45,
    )
    fig.savefig(OUT / "probe.png", dpi=230)
    plt.close(fig)


if __name__ == "__main__":
    draw()
