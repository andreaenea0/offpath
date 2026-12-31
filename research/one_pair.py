"""A single compensating exchange in a periodic, initially balanced isotope texture."""

import numpy as np
from carbon import BASIS, CASES, field
from flint import arb, ctx
from isotope_order import FILES, POINTS, RATIO, Q, blocks

from offpath.isotope import axial, moments_from_pairs, order, periodic, unfold


def exchanged(n):
    """Y on A and Z on B. Exchange one heavy A with one light B."""
    if n < 2 or n % 2:
        raise ValueError("use an even cubic repeat")
    i, j, k = np.indices((n,) * 3)
    a = (-1) ** (i + k)
    b = (-1) ** (i + j)
    assert a[0, 0, 1] == -1 and b[0, 0, 0] == 1
    a[0, 0, 1] = 1
    b[0, 0, 0] = -1
    return np.stack((a, b), axis=-1)


def estimate(h, n):
    """Evaluate the angular order estimate using only three parent responses."""
    x, y, z = axial(h[:3, :3, :3])[:, 1]
    beta = np.sqrt(RATIO)
    g = (1 - beta) / (4 * (1 + beta))
    return 2 / n**3 + (1 - 4 / n**3) * g * (y - z) / x


def certify_sign(h):
    """An interval test at n=8 conditional on three real axial data.

    Allow an independent error of 19 THz^2 on each of the three scalars.
    This is a sensitivity test. It places no bound on DFPT systematics.
    """
    with ctx.workprec(128):
        x, y, z = [arb(float(v), 19) for v in axial(h[:3, :3, :3])[:, 1]]
        eta = arb(2) / 512
        beta = (arb(12) / arb("13.00335483507")).sqrt()
        gamma = (1 - beta) / (4 * (1 + beta))
        value = eta * x + (1 - 2 * eta) * gamma * (y - z)
        if not (x < 0 and value > 0):
            raise ArithmeticError("sign reversal unresolved")


def diagonalise(n):
    m = field("gp8")
    a = exchanged(n)
    spins = a.reshape(-1, 2)
    raw = moments_from_pairs(m, Q, a, RATIO)
    h = m.matrices(POINTS @ BASIS)
    calibration = (1 - RATIO) * axial(h[0, :3, :3])[1]
    measured = unfold(periodic(m, Q, (n,) * 3), spins, RATIO).moments()
    rel = measured[:, 1] / calibration
    np.testing.assert_allclose(measured, raw, atol=1e-8, rtol=0)
    np.testing.assert_allclose(rel[:2], [estimate(h, n), order(spins)], atol=1e-9, rtol=0)
    print(
        f"{2 * n**3} sites, dense residual={abs(measured - raw).max():.3e} THz^2, "
        f"angular={rel[0]:+.9f}, canonical={rel[1]:+.9f}"
    )


def check():
    for name in CASES + tuple(FILES):
        m = field(name) if name in CASES else None
        h = m.matrices(POINTS @ BASIS) if m is not None else blocks(name)
        certify_sign(h)
        values = []
        for n in (4, 6, 8, 12, 16, 32):
            val = estimate(h, n)
            values.append(val)
            if m is not None:
                exact = moments_from_pairs(m, Q, exchanged(n), RATIO)
                calibration = (1 - RATIO) * axial(h[0, :3, :3])[1]
                np.testing.assert_allclose(
                    exact[:2, 1] / calibration, [val, 2 / n**3], atol=1e-11, rtol=0
                )
        print(f"{name:6s} " + " ".join(f"{v:+.8f}" for v in values))
    print("All 8-cell-per-axis signs survive ±19 THz² per axial input.")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dense", action="store_true", help="also solve the 3072-dimensional eigenproblem"
    )
    args = parser.parse_args()
    check()
    diagonalise(4)
    if args.dense:
        diagonalise(8)
