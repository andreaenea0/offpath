"""Plot the measured silicon design. All positions, labels and errors come from data."""

from itertools import combinations, product
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matched import readout
from matplotlib.patches import Polygon
from silicon import PLAN, POINTS, reduced, relative

from offpath.diamond import FCC

OUT = Path(__file__).resolve().parents[1] / "docs/figures"
NAVY, SEA, RUST = "#132c45", "#006e68", "#b13d21"
MUTED, GRID = "#496179", "#cfdbdf"


def crystal(ax):
    # Conventional cube in units of 2a, with its inscribed periodic prism.
    grid = PLAN.target
    points = grid.representatives[:, None, :] + np.array([[0] * 3, [0.25] * 3])
    xyz = (points.reshape(-1, 3) @ FCC / 4 + [0.46, 0.44, 0.55]) % 1
    inside = (abs(xyz[:, 0] - 0.5) + abs(xyz[:, 2] - 0.5)) < 0.5
    assert inside.sum() == 32
    u, v = np.deg2rad([32, 21])
    view = np.array(
        [
            [np.cos(u), 0, -np.sin(u)],
            [-np.sin(u) * np.sin(v), np.cos(v), -np.cos(u) * np.sin(v)],
            [np.sin(u) * np.cos(v), np.sin(v), np.cos(u) * np.cos(v)],
        ]
    ).T

    def project(p):
        return ((np.asarray(p) - 0.5) @ view)[..., :2]

    cube = np.array(list(product([0, 1], repeat=3)))
    for i, j in combinations(range(8), 2):
        if np.sum(abs(cube[i] - cube[j])) == 1:
            ax.plot(*project(cube[[i, j]]).T, lw=0.85, color="#a6b6c0", zorder=-2)
    for h in [0, 1]:
        a = np.array([[0, h, 0.5], [0.5, h, 0], [1, h, 0.5], [0.5, h, 1]])
        ax.add_patch(Polygon(project(a), facecolor="#e2f1eb", edgecolor=SEA, lw=1.0, zorder=-1))
        if not h:
            for p in a:
                ax.plot(*project([p, p + [0, 1, 0]]).T, lw=0.95, color=SEA, zorder=-1)
    for i, j in combinations(range(len(xyz)), 2):
        if np.linalg.norm(xyz[i] - xyz[j]) < 0.217:
            active = inside[i] and inside[j]
            ax.plot(
                *project(xyz[[i, j]]).T,
                color="#678993" if active else GRID,
                lw=0.95 if active else 0.68,
                zorder=1 if active else 0,
            )
    for i in np.argsort((xyz @ view)[:, 2]):
        color = (SEA if i % 2 else NAVY) if inside[i] else "#c5d1d7"
        ax.scatter(
            *project(xyz[i]),
            s=36 if inside[i] else 20,
            color=color,
            ec="white",
            lw=0.68,
            zorder=2,
        )
    p = project(xyz[0])
    ax.scatter(*p, s=72, ec="white", lw=1.1, color=RUST, zorder=3)
    ax.set(xlim=(-0.79, 0.79), ylim=(-0.77, 0.77), aspect="equal")
    ax.axis("off")


def layers(ax):
    for k in range(4):
        left = (k % 2) * 5.3
        bottom = (1 - k // 2) * 5.6
        for line in range(4):
            ax.plot([left, left + 3], [bottom + line] * 2, lw=0.66, color=GRID)
            ax.plot([left + line] * 2, [bottom, bottom + 3], lw=0.66, color=GRID)
        for i, (h, j, l) in enumerate(np.rint(4 * POINTS).astype(int)):
            if j != k:
                continue
            present = i in PLAN.measured
            ax.scatter(
                left + h,
                bottom + l,
                s=57,
                linewidths=1.5,
                edgecolors=SEA if present else RUST,
                facecolors=SEA if present else "white",
                zorder=3,
            )
        ax.text(left + 1.5, bottom + 3.68, rf"$k={k}$", ha="center", va="center", fontsize=13)
    ax.set(xlim=(-0.8, 9.1), ylim=(-0.7, 10), aspect="equal")
    ax.axis("off")


def errors(ax):
    observed = readout("full")[2][0].reshape(-1, 6)
    d = reduced("diamond")[:, :, 2]
    control = d.copy()
    control[:, :3] = control[:, :3].real
    labels = []
    for i, q in enumerate(np.rint(4 * POINTS).astype(int)):
        if i in PLAN.measured or tuple(q) > tuple(-q % 4):
            continue
        y = 7 - len(labels)
        labels.append(" ".join(map(str, q)))
        a, b = [100 * relative(x[i], observed[i]) for x in (d, control)]
        ax.plot([a, b], [y, y], color="#a8bac1", lw=1.3, zorder=0)
        ax.scatter(b, y, s=52, edgecolors=RUST, facecolors="white", lw=1.45, zorder=3)
        ax.scatter(a, y, s=27, c=SEA, ec="white", lw=0.45, zorder=4)
    ax.set(xscale="log", xlim=(0.007, 12), ylim=(-0.6, 7.6))
    ax.set_yticks(range(8), labels[::-1], fontsize=10)
    ax.set_xticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.tick_params(length=0, pad=5, colors=MUTED)
    ax.grid(which="major", axis="x", color=GRID, lw=0.7)
    ax.spines[:].set_visible(False)


def plot():
    mpl.rcParams.update(
        {"mathtext.fontset": "stix", "font.size": 11, "text.color": NAVY, "pdf.fonttype": 42}
    )
    fig = plt.figure(figsize=(12, 4), facecolor="white")
    crystal(fig.add_axes([0.005, 0.125, 0.315, 0.68]))
    layers(fig.add_axes([0.34, 0.116, 0.265, 0.69]))
    errors(fig.add_axes([0.713, 0.194, 0.265, 0.565]))
    for x, label, title, sub in [
        (0.018, "a", "One displaced silicon atom", "32 of 64 sites in the periodic cell"),
        (0.345, "b", "Reciprocal layers", r"Primitive labels   $\mathbf{q}=(h,k,\ell)/4$"),
        (0.644, "c", "Independent force test", "Relative error in the z column  (%)"),
    ]:
        fig.text(x, 0.911, label, fontsize=15, weight="bold", color=RUST)
        fig.text(x + 0.026, 0.911, title, fontsize=13.1, weight="medium")
        fig.text(x + 0.026, 0.847, sub, fontsize=10.6, color=MUTED)
    fig.text(
        0.159, 0.044, r"Opposite shifts along  $[111]$", ha="center", fontsize=11, color=MUTED
    )
    for x, t, c, solid in [
        (0.357, "Sampled", SEA, True),
        (0.477, "Inferred", RUST, False),
        (0.658, "Predicted", SEA, True),
        (0.776, "Local odd part removed", RUST, False),
    ]:
        fig.add_artist(
            plt.Line2D(
                [x],
                [0.058],
                marker="o",
                ms=6.7,
                mec=c,
                mfc=c if solid else "white",
                mew=1.4,
                transform=fig.transFigure,
            )
        )
        fig.text(x + 0.012, 0.044, t, color=NAVY, fontsize=10.3)
    for ext in ["pdf", "png"]:
        fig.savefig(
            OUT / f"diamond.{ext}",
            dpi=220,
            metadata={"CreationDate": None} if ext == "pdf" else None,
        )


if __name__ == "__main__":
    plot()
