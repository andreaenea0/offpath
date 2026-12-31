"""A 36-entry check on the least sampled orbit of the 108-point design."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from diamond_figure import MUTED, NAVY, OUT, RUST
from silicon import third_test


def plot():
    prediction, measurement = third_test()
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "signed", ["#97411e", "#d88b61", "#f7f7f2", "#68aaa4", "#025457"]
    )
    residual = mpl.colors.LinearSegmentedColormap.from_list(
        "positive", ["#f4f6f7", "#b2cbdb", "#5889ab", "#193554"]
    )
    mpl.rcParams.update({"mathtext.fontset": "stix", "text.color": NAVY, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    fig.subplots_adjust(left=0.045, right=0.99, top=0.765, bottom=0.09, wspace=0.23)
    names = [f"${s}_{i}$" for s in ("A", "B") for i in ("x", "y", "z")]
    data = [
        ("a", "Real part", prediction.real, 135, cmap),
        ("b", "Imaginary part", prediction.imag, 55, cmap),
        ("c", "Absolute error", abs(prediction - measurement) * 1000, 18, residual),
    ]
    for ax, (panel, label, matrix, cap, color) in zip(axes, data, strict=True):
        ax.text(
            -0.115, 1.235, panel, size=15, color=RUST, weight="bold", transform=ax.transAxes
        )
        ax.text(0.005, 1.235, label, size=14, transform=ax.transAxes)
        subtitle = (
            r"Prediction  (THz$^2$)"
            if panel != "c"
            else r"Against raw forces  ($10^{-3}$ THz$^2$)"
        )
        ax.text(0.005, 1.13, subtitle, size=11, color=MUTED, transform=ax.transAxes)
        scale = mpl.colors.Normalize(0 if panel == "c" else -cap, cap)
        ax.imshow(matrix, cmap=color, norm=scale, interpolation="none")
        ax.set_xticks(range(6), names, fontsize=11)
        ax.set_yticks(range(6), names, fontsize=11)
        ax.tick_params(length=0, pad=5, colors=MUTED)
        ax.xaxis.tick_top()
        ax.spines[:].set_visible(False)
        for t in np.arange(0.5, 5, 1):
            for draw in (ax.axhline, ax.axvline):
                draw(t, color="white", lw=3.0 if t == 2.5 else 0.8)
        for (i, j), v in np.ndenumerate(matrix):
            fg = "white" if abs(v) / cap > 0.63 else NAVY
            text = f"{v:.1f}".replace("-", "−") if abs(v) > 0.049 else "0"
            ax.text(j, i, text, ha="center", va="center", fontsize=9.4, color=fg)
    fig.savefig(OUT / "matrix.png", dpi=210)
    fig.savefig(OUT / "matrix.pdf", metadata={"CreationDate": None})


if __name__ == "__main__":
    plot()
