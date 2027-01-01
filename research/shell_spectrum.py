"""Test L = 2K with Fourier samples of an unresolved two-shell spectrum."""

import argparse
from itertools import product
from math import pi

import numpy as np
from nv_parity import SPLITTING_MHZ, TENSORS, carrier, exchanged_shells, lines

OUTER = 14.0  # MHz, illustration of an equivalent, unpolarized outer orbit
PAIRS = np.array(list(product(range(4), range(7))))
BAD = PAIRS[:, 1] != 2 * PAIRS[:, 0]


def matched(level=0.4):
    """Three matched arguments in microseconds, in increasing time order."""
    if not 0 < level < np.cos(2 * pi * OUTER / SPLITTING_MHZ) ** 2:
        raise ValueError("the level must be bracketed on all three branches")

    def residual(t):
        return np.cos(pi * SPLITTING_MHZ * t) * np.cos(pi * OUTER * t) ** 2 - level

    ts = []
    for a, b in [(0, 0.5), (1.5, 2), (2, 2.5)]:
        lo, hi = a / SPLITTING_MHZ, b / SPLITTING_MHZ
        for _ in range(60):
            mid = (lo + hi) / 2
            if (residual(mid) > 0) == (residual(lo) > 0):
                lo = mid
            else:
                hi = mid
        ts.append((lo + hi) / 2)
    ts = np.array(ts)
    u = np.log(np.cos(pi * OUTER * ts))
    left = (u[1] - u[2]) / (u[0] - u[2])
    return ts, np.array([left, -1.0, 1 - left])


def response(times, tensor=None, sigma=0.0, outer=OUTER, *, shift=0.0):
    """Real Fourier response, rows indexed by PAIRS. Tensor=None is the secular model."""
    y = np.cos(pi * outer * times)
    r = []
    for k in range(4):
        if tensor is None:
            r.append(np.cos(pi * SPLITTING_MHZ * times) ** k * np.cos(2 * pi * shift * times))
        else:
            f, area = np.array(lines(k, tensor)).T
            r.append(area @ np.cos(2 * pi * np.outer(f - carrier() + shift, times)))
    return np.array([r[k] * y**ell for k, ell in PAIRS]) * np.exp(
        -2 * (pi * sigma * times) ** 2
    )


def exchange():
    """Distribution of counts for one directed probe per polarity."""
    return np.array(
        [
            np.bincount((7 * k + ell).ravel(), minlength=28) / k.size
            for _, d, _, k, ell in exchanged_shells()
            if d == 0
        ]
    )


# A flag covers every pair except (1, 2) and (2, 4), including the two
# extreme first-shell counts even when L = 2K.
FLAG = BAD | np.isin(PAIRS[:, 0], [0, 3])


def design(tensors):
    """Exploratory fit on a 3 x 3 parameter grid. Verification does not need SciPy."""
    from scipy.optimize import linprog

    t = np.arange(1, 101) * 0.001
    blocks = np.array(
        [
            response(t, tensor, s, b)
            for tensor in tensors
            for s in (4.9, 5, 5.1)
            for b in (13.98, 14, 14.02)
        ]
    )
    valid = blocks[:, ~FLAG].reshape(-1, len(t))
    other = blocks[:, FLAG].reshape(-1, len(t))
    size = 2 * len(t)
    a, b = len(valid), len(other)
    mat = np.vstack([valid, -valid, -other])
    # Variables are positive and negative weights, null bias, flagged floor.
    fit = linprog(
        np.r_[np.zeros(size), 2, -9 / 512],
        A_ub=np.vstack(
            (
                np.c_[
                    mat,
                    -mat,
                    np.r_[-np.ones(2 * a), np.zeros(b)],
                    np.r_[np.zeros(2 * a), np.ones(b)],
                ],
                np.r_[np.ones(size), 0, 0],
            )
        ),
        b_ub=np.r_[np.zeros(len(mat)), 1],
        method="highs-ipm",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    w = fit.x[: len(t)] - fit.x[len(t) : size]
    print("sampled margin", -fit.fun)
    for i in np.flatnonzero(w):
        print(f"    ({i + 1}, {w[i]:.13f}),")


# Times in ns and signed coefficients of two spin-model filters.
FIRST = (
    (1, 0.0238845408394),
    (5, 0.0018190279976),
    (8, -0.0101586851670),
    (14, -0.0408491471175),
    (15, -0.0072801232867),
    (23, 0.0471683412787),
    (30, 0.1576615799491),
    (45, 0.0309867977115),
    (60, -0.0577710805203),
    (75, 0.1352716499979),
    (83, -0.0634951040801),
    (90, -0.4236539220542),
)
ALL = (
    (1, -0.0010429226736),
    (5, 0.0147658337441),
    (9, -0.0099823922683),
    (10, -0.0003731616365),
    (13, 0.0281948073146),
    (16, -0.0029930709273),
    (17, -0.0184576375678),
    (20, 0.0040340689250),
    (24, 0.0155449584458),
    (28, -0.0523951351353),
    (32, 0.1347040248902),
    (45, -0.0054930884474),
    (53, 0.0072007443214),
    (56, -0.0512847755255),
    (57, -0.0340008547174),
    (64, -0.0545575091873),
    (65, -0.0147111297843),
    (66, -0.0063066763751),
    (71, 0.0122623028312),
    (72, 0.0432469815142),
    (78, 0.0258858383232),
    (79, 0.0251504196709),
    (80, 0.0380736420087),
    (87, -0.0983752734317),
    (93, -0.1528622007882),
    (94, -0.0549221241574),
    (97, -0.0639464530738),
    (98, -0.0292319723139),
)


def envelope(rule, tensors, steps=80):
    """Bound the response over the rectangle, excluding floating-point error."""
    time, w = np.array(rule).T
    t = time * 0.001
    assert np.abs(w).sum() < 1.00000001
    s = np.linspace(4.9, 5.1, steps + 1)[:, None]
    b = np.linspace(13.98, 14.02, steps + 1)[:, None]
    a = 2 * pi * t
    gauss = np.exp(-0.5 * (s * a) ** 2)
    y = np.cos(b * a / 2)
    z = np.exp(-0.5 * (4.9 * a) ** 2)
    # Bilinear interpolation, one univariate second-derivative remainder per axis.
    err = (
        (abs(w) * z)
        @ ((a**2 + 5.1**2 * a**4) * (0.2 / steps) ** 2 + 9 * a**2 * (0.04 / steps) ** 2)
        / 8
    )
    bias, floor = 0.0, np.inf
    for tensor in tensors:
        block = response(t, tensor, 0, 0) * w
        by_pair = (block[:, None, :] * y[None, :, :] ** PAIRS[:, 1, None, None]) @ gauss.T
        bias = max(bias, np.max(abs(by_pair[~FLAG])) + err)
        floor = min(floor, np.min(by_pair[FLAG]) - err)
    return bias, floor


def check():
    t, w = matched()
    values = response(t) @ w
    print("Matched times (ns)", 1000 * t, "weights", w)
    print("Minimum off-rule response", min(values[BAD]), "exchange A, B", exchange() @ values)
    np.testing.assert_allclose(values[~BAD], 0, atol=1e-14)
    assert min(values[BAD]) > 0
    print("Three times on the nonsecular parent", (response(t, 1) @ w)[~FLAG].mean())
    for rule, tensors, bias_cap, floor_req in [
        (FIRST, (1,), 2.5e-6, 0.00146),
        (ALL, tuple(TENSORS), 8.3e-7, 0.000105),
    ]:
        bias, floor = envelope(rule, tensors)
        assert bias < bias_cap and floor > floor_req
        margin = floor_req * 9 / 512 - 2 * bias_cap
        assert margin > 0
        print(
            f"{len(rule)} samples, null bias ≤ {bias:.4g}, flagged floor ≥ {floor:.7f}, "
            f"separation ≥ {margin:.3g}"
        )
    time, w = np.array(ALL).T
    wrong = (response(time * 0.001, 1, 5, 13.7) @ w)[~FLAG].mean()
    shifted = (response(time * 0.001, 3, 5, 14, shift=0.050) @ w)[~FLAG].mean()
    assert shifted > 1.8e-6
    print(f"+50 kHz frequency offset, parent score {shifted:.5g}")
    # A reassignment to a plausible scalar scale for the actual r²=11 group.
    # This is a stress test of the original filter, not a spin-Hamiltonian fit.
    revised = response(time * 0.001, 1, 5, 4.2) @ w
    assert revised[~FLAG].mean() > 0.023 > revised[FLAG].min()
    print(f"4.2 MHz, perfect parent score {revised[~FLAG].mean():.6f}")
    assert wrong > 9e-6
    print(f"13.7 MHz instead of 14 MHz, parent score {wrong:.5g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--design", action="store_true", help="repeat the optional SciPy searches"
    )
    if parser.parse_args().design:
        design((1,))
        design(tuple(TENSORS))
    else:
        check()
