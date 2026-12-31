"""Make the 90-site twin and missing-line figure. All 270 omissions are recalculated."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from carbon import field
from order_figure import GRAY, INK, PALE, RUST, TEAL
from twins import Q_STAR, RATIO, SHAPE, assemble, solve

from offpath.circular import missing_band, projection, recover

OUT = Path(__file__).resolve().parents[1] / "docs/figures/circular.png"


def data():
    rng = np.random.default_rng(617)
    n = np.prod(SHAPE)
    a = np.array([rng.permutation(np.where(np.arange(n) < c, 1, -1)) for c in [23, 22]]).T
    cells = np.indices(SHAPE).reshape(3, n).T
    twin = a[np.ravel_multi_index((-cells % SHAPE).T, SHAPE), ::-1]
    phase = -2 * np.pi * Q_STAR.sum() / 4
    m = field("gp8")
    parent, _ = assemble(m, (1, 1, 1), Q_STAR)
    k, p = assemble(m, SHAPE, Q_STAR)
    y, u, tensor, signed = solve(k, p, phase, a)
    z, _, other, opposite = solve(k, p, phase, twin)
    grid = np.linspace(27, 36, 1801)

    def smooth(lam):
        return np.exp(-0.5 * ((grid[:, None] - np.sqrt(lam)) / 0.045) ** 2)

    # Real direction along the momentum transfer.
    d = Q_STAR / np.linalg.norm(Q_STAR)
    linear = [smooth(lam) @ (d @ t @ d) for lam, t in [(y, tensor), (z, other)]]
    circular = [smooth(y) @ signed, smooth(z) @ opposite]
    w = abs(u @ projection(phase).T) ** 2
    omissions = []
    for i in range(len(y)):
        keep = np.arange(len(y)) != i
        args = (parent, RATIO, phase, y[keep], w[keep])
        omissions.append((recover(*args), *missing_band(*args, None, 0.5)))
    naive, low, high = np.array(omissions).T
    np.testing.assert_allclose([low, high], 1 / 45, rtol=0, atol=1e-8)
    print(f"{(naive < 0).sum()} wrong signs out of {len(y)}")
    return grid, linear, circular, np.sqrt(y), naive, (low + high) / 2


def main():
    grid, linear, circular, freq, naive, corrected = data()
    fig = plt.figure(figsize=(12, 4.8), facecolor="white")
    fig.subplots_adjust(left=0.082, right=0.98, top=0.824, bottom=0.17)
    gs = fig.add_gridspec(2, 2, hspace=0.21, wspace=0.35, width_ratios=(1.03, 1.0))
    a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    for ax, title, label in [(a, "Inversion twins", "a"), (c, "One missing line", "b")]:
        x = ax.get_position().x0
        fig.text(x - 0.05, 0.921, label, fontsize=15, weight="bold")
        fig.text(x, 0.921, title, fontsize=14, weight="medium")
    for ax, curves, label in [
        (a, linear, "Linear weight"),
        (b, circular, "Circular difference"),
    ]:
        ax.axhline(0, color=PALE, lw=0.8)
        ax.plot(grid, curves[0], color=TEAL, lw=1.85, label=r"$\eta=+1/45$")
        ax.plot(grid, curves[1], color=RUST, lw=1.3, ls=(0, (3, 2)), label=r"$\eta=-1/45$")
        ax.set(xlim=(27, 36), ylabel=label, xticks=[27, 29, 31, 33, 35])
    a.tick_params(labelbottom=False)
    a.set_ylim(bottom=0)
    a.legend(frameon=False, loc="upper right", fontsize=11, handlelength=2.4, borderaxespad=0)
    b.set(xlabel="Frequency (THz)", ylim=(-0.073, 0.073), yticks=[-0.05, 0, 0.05])
    c.set_yscale("symlog", linthresh=0.04, linscale=0.82)
    ticks = [-1, -0.1, -0.03, 0, 0.03, 0.1, 1]
    c.set_yticks(ticks, [str(v).replace("-", "−") for v in ticks])
    c.minorticks_off()
    c.axhline(0, color=GRAY, lw=0.8, zorder=-1)
    c.scatter(freq, naive, color=np.where(naive < 0, RUST, INK), s=12, lw=0, alpha=0.75)
    c.plot(freq, corrected, lw=1.7, color=TEAL)
    c.text(6, 0.034, "Recovered order", color=TEAL, va="bottom", fontsize=10)
    c.annotate(
        "Line 152",
        (freq[151], naive[151]),
        xytext=(35.0, -0.08),
        fontsize=10,
        color=RUST,
        arrowprops={"arrowstyle": "-", "lw": 0.8, "color": RUST, "shrinkB": 4},
    )
    c.scatter(freq[151], naive[151], facecolor="none", edgecolor=RUST, lw=1, s=52)
    c.set(
        xlim=(5, 40.5),
        ylim=(-2.2, 3.2),
        xticks=[5, 10, 15, 20, 25, 30, 35, 40],
        xlabel="Frequency of omitted line (THz)",
        ylabel=r"Inferred order  $\widehat{\eta}$",
    )
    fig.savefig(OUT, dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    main()
