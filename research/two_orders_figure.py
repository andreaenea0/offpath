"""Plot the two competing displacement laws and their different 444 predictions."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from order_figure import GRAY, INK, RUST, TEAL
from recoil_carbon import GAIN, LATTICE, covariance, modes
from two_orders import DATA, EPS, NODES, ORDERS

OUT = Path(__file__).resolve().parents[1] / "docs/figures/two-orders.png"


def adversary(row):
    """Float reconstruction for plotting only. The proof uses Arb."""
    theta = np.ravel(NODES) / 100
    sub = np.repeat([0, 1], 6)
    k = np.array(ORDERS)[:, None]
    basis = np.exp(1j * k * (theta - sub * np.pi / 2) - 0.5 * (k / 20) ** 2)
    moment = np.stack((np.ones_like(theta), theta, theta**2 + 1 / 400))
    matrix = np.vstack([moment * (sub == 0), moment * (sub == 1), basis.real, basis.imag])
    m = (1 - GAIN / 256) / 2
    target = np.array(
        [
            m,
            0,
            m * row["var_A"],
            1 - m,
            0,
            (1 - m) * row["var_B"],
            *[row[f"re{i}"] for i in ORDERS],
            *[row[f"im{i}"] for i in ORDERS],
        ]
    )
    inv = np.linalg.inv(matrix)
    weights = inv @ target
    assert np.min(weights) > 0
    q = np.cos(4 * theta) * np.exp(-8 / 400) @ inv
    return weights, 1000 * (q @ target - row["re4"]), 1000 * EPS * abs(q[6:]).sum()


def densities(ax, weight):
    omega, v, mass = modes("gp8", 8)
    cov = covariance(omega, v, mass, 1200)
    var = cov[::2].sum((1, 2)) * (2 * np.pi / LATTICE["gp8"]) ** 2
    theta = np.linspace(-0.68, 0.7, 800)

    def density(w, center, variance):
        return (w / w.sum()) @ (
            np.exp(-0.5 * (theta - center) ** 2 / variance) / np.sqrt(2 * np.pi * variance)
        )

    raw = density(1 / mass[::2], 0, var[:, None])
    alt = density(weight[:6], np.array(NODES[0])[:, None] / 100, 1 / 400)
    for y, c, label in [
        (raw, TEAL, r"$+1/256$   Harmonic"),
        (alt, RUST, r"$-1/256$   Asymmetric"),
    ]:
        ax.plot(theta, y, color=c, lw=1.9, label=label)
        ax.fill_between(theta, y, color=c, alpha=0.09)
    ax.legend(loc="upper left", frameon=False, fontsize=10, handlelength=1.2, borderaxespad=0)
    ax.set(
        xlim=(-0.6, 0.6),
        ylim=(0, 5.95),
        xlabel=r"Displacement phase  $\xi$  (rad)",
        ylabel="Probability density",
        yticks=[0, 1, 2, 3, 4, 5],
        xticks=[-0.5, 0, 0.5],
    )


def intervals(ax, r):
    ax.axvline(0, color=INK, lw=0.85)
    ax.axvline(1000 / 256, color=GRAY, lw=1, ls=(0, (3, 3)))
    for y, name, label in [
        (2, "gaussian", "Gaussian · 111, 333"),
        (1, "even2", "Even · 111, 333"),
        (0, "even3", "Even · 111, 333, 555"),
    ]:
        lo, hi = [1000 * r[name + x] for x in ("_lower", "_upper")]
        c = TEAL if lo > 0 else GRAY
        ax.text(
            -19.5,
            y + 0.26,
            label,
            ha="left",
            fontsize=10.4,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.4},
        )
        ax.plot([lo, hi], [y, y], color=c, marker="|", ms=9, lw=2, mew=1.35)
    ax.set(
        xlim=(-20.75, 28),
        ylim=(-0.31, 2.7),
        yticks=[],
        xlabel=r"Light-fraction difference  $\eta$  ($10^{-3}$)",
    )
    ax.spines["left"].set_visible(False)


def gap(ax, rows):
    ax.axvline(0, color=TEAL, lw=1.65)
    ax.text(-0.06, 1.43, "Harmonic", color=TEAL, fontsize=10.2, ha="right")
    for y, (label, r) in enumerate(zip(("Phonix", "PBE"), rows, strict=True)):
        _, x, err = adversary(r)
        ax.text(-1.51, y + 0.22, label, fontsize=10.5)
        ax.plot([x - err, x + err], [y, y], color=RUST, marker="|", ms=9, lw=2, mew=1.25)
        ax.scatter(x, y, s=28, color=RUST, edgecolor="white", linewidth=0.65, zorder=3)
    ax.set(
        yticks=[],
        ylim=(-0.36, 1.72),
        xlim=(-1.58, 0.08),
        xticks=[-1.5, -1, -0.5, 0],
        xlabel=r"Shift in  $\mathrm{Re}\, F_{444}$  ($10^{-3}$)",
    )
    ax.spines["left"].set_visible(False)


def main():
    with DATA.open() as f:
        rows = {
            r["model"]: {k: float(v) for k, v in r.items() if k != "model"}
            for r in csv.DictReader(f)
            if r["temperature_K"] == "1200" and r["sites"] == "1024"
        }
    fig, axes = plt.subplots(
        1, 3, figsize=(12.7, 3.8), gridspec_kw={"width_ratios": [1.07, 1.04, 0.92]}
    )
    fig.subplots_adjust(left=0.055, right=0.977, top=0.8, bottom=0.215, wspace=0.31)
    first = rows["gp8"]
    intervals(axes[0], first)
    densities(axes[1], adversary(first)[0])
    gap(axes[2], [rows["mp-66"], first])
    for ax, letter, title in zip(
        axes,
        "abc",
        ["Assumptions at 1,200 K", "Same three coefficients", "A fourth measurement"],
        strict=True,
    ):
        x = ax.get_position().x0
        fig.text(x - 0.032, 0.907, letter, weight="bold", fontsize=14)
        fig.text(x, 0.907, title, fontsize=12.8, weight="medium")
    fig.savefig(OUT, dpi=210, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
