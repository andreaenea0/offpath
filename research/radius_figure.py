"""Orthographic projection of the first intact tetrahedron in an NV-centred ball."""

from itertools import combinations
from math import sqrt

import matplotlib.pyplot as plt
import numpy as np
from domain_figure import DEST, style
from probe_radius import N, V, distance, intact, neighbours, patch
from shell_figure import GRAY, INK, RED, TEAL, heading

CENTER = (-1, 1, 3)


def projection(points):
    """Choose one common view by separating the projected sites."""
    delta = np.array([np.subtract(b, a) for a, b in combinations(points, 2)])
    j = np.arange(2400)
    z = (j + 0.5) / len(j)
    phase = np.pi * (sqrt(5) - 1) * j
    views = np.c_[np.sqrt(1 - z * z) * np.cos(phase), np.sqrt(1 - z * z) * np.sin(phase), z]
    dist = np.min((delta**2).sum(axis=1)[:, None] - (delta @ views.T) ** 2, axis=0)
    view = views[np.argmax(dist)]
    # Orient the outward radial direction up.
    extra = max(neighbours(CENTER), key=distance)
    axis = np.cross(view, np.subtract(extra, V))
    axis /= np.linalg.norm(axis)
    rotation = np.array([axis, np.cross(axis, view)])
    return {p: rotation @ (np.subtract(p, V)) for p in points}


def draw():
    style()
    fig = plt.figure(figsize=(13.25, 4.45))
    heading(fig, 0.021, "a", "The first 33 carbon sites")
    heading(fig, 0.336, "b", "One intact tetrahedron")
    heading(fig, 0.693, "c", "Four labels across three shells")
    points = patch(18)
    vertices = neighbours(CENTER)
    assert not intact(points) and len(vertices - points) == 1
    (extra,) = vertices - points
    pos = projection(sorted(points | vertices | {N, V}))
    for i in [0, 1]:
        ax = fig.add_axes([0.013 + i * 0.318, 0.132, 0.29, 0.715], aspect="equal")
        ax.set(xlim=(-4.4, 4.4), ylim=(-4.12, 4.8))
        ax.axis("off")
        for a, b in combinations(sorted(points | {V, N}), 2):
            if distance(a, b) != 3:
                continue
            broken = a in (V, N) or b in (V, N)
            ax.plot(
                *np.stack([pos[a], pos[b]]).T,
                c="#aebec7" if not i else "#d2dee1",
                ls=(0, (2, 2)) if broken else "-",
                lw=0.95,
                zorder=1,
            )
        ax.scatter(
            *np.stack([pos[p] for p in sorted(points)]).T,
            fc=INK if i == 0 else "#bdcbd3",
            ec="white",
            lw=0.8,
            s=48,
            zorder=2,
        )
        ax.scatter(*pos[N], marker="s", fc=RED, ec="white", lw=1, s=75, zorder=4)
        ax.scatter(*pos[V], marker="o", fc="white", ec=RED, lw=1.6, s=75, zorder=4)
        if i:
            for a, b in combinations(vertices, 2):
                ax.plot(*np.stack([pos[a], pos[b]]).T, c=TEAL, lw=1, alpha=0.64, zorder=3)
            for a in vertices:
                ax.plot(*np.stack([pos[a], pos[CENTER]]).T, c=INK, lw=1.25, zorder=3)
                ax.scatter(*pos[a], fc=TEAL, ec="white", s=95, zorder=4)
            ax.scatter(*pos[CENTER], fc=INK, ec="white", s=41, zorder=4)
            ax.annotate(
                "19",
                xy=pos[extra],
                xytext=(1.74, 4.04),
                color=TEAL,
                va="center",
                arrowprops={"arrowstyle": "-", "color": TEAL, "shrinkB": 6},
            )
        else:
            for x, m, fc, t in [
                (0.056, "s", RED, "Nitrogen"),
                (0.161, "o", "white", "Vacancy"),
            ]:
                fig.add_artist(
                    plt.Line2D(
                        [x],
                        [0.076],
                        marker=m,
                        mec=RED,
                        mfc=fc,
                        mew=1.3,
                        ms=7,
                        transform=fig.transFigure,
                    )
                )
                fig.text(x + 0.011, 0.076, t, va="center", color=GRAY, fontsize=10.4)
    fig.text(
        0.48,
        0.076,
        "Three inner sites + one at 3.89 Å",
        ha="center",
        va="center",
        color=TEAL,
        fontsize=10.5,
    )
    ax = fig.add_axes([0.693, 0.24, 0.275, 0.55])
    for i, k in enumerate([3, 8, 11, 16, 19]):
        n = sum(distance(p) == k for p in patch(19))
        keep = sum(distance(p) == k for p in vertices)
        y = np.arange(n) + 1
        ax.scatter(np.full(n, i), y, s=52, fc=[TEAL] * keep + ["#cbd7dc"] * (n - keep))
        ax.text(i, n + 1.15, str(n), ha="center", color=GRAY, fontsize=10)
    ax.set(
        xlim=(-0.5, 4.5),
        ylim=(0, 14.7),
        xticks=np.arange(5),
        xticklabels=["3", "8", "11", "16", "19"],
        yticks=[],
    )
    ax.set_xlabel(r"Squared distance from vacancy  $(a/4)^2$", labelpad=9)
    ax.spines["left"].set_visible(False)
    ax.text(0, 1.05, "Carbon sites by shell", transform=ax.transAxes, color=GRAY)
    fig.savefig(DEST / "probe-radius.png", dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
