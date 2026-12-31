"""Coherent displacement spectra, inversion twins and masked frequency bands."""

import argparse

import numpy as np
from carbon import field
from isotope_order import CHAR, FILES, RATIO, TARGET, Q, blocks
from one_pair import exchanged

from offpath.circular import missing_band, projection, recover
from offpath.isotope import fold, order, periodic

PHASE = -2 * np.pi * TARGET.sum() / 4


def spectrum(k, labels):
    """Return frequencies squared and observable coherent circular weights."""
    s = np.repeat(np.where(labels.ravel() > 0, 1, np.sqrt(RATIO)), 3)
    lam, v = np.linalg.eigh(s[:, None] * k * s)
    assert lam[0] > 1e-10 * lam[-1]
    u = (v * s[:, None]).reshape(len(labels), 6, -1).sum(axis=0) / np.sqrt(len(labels))
    return lam, abs(u.T @ projection(PHASE).T) ** 2


def direct_test(case):
    h = blocks(case)
    k = fold(h, CHAR)
    worst = np.zeros(3)
    errors = []
    for label in range(256):
        a = (1 - 2 * ((label >> np.arange(8)) & 1)).reshape(4, 2)
        y, w = spectrum(k, a)
        eta = recover(h[0], RATIO, PHASE, y, w)
        x = h[0].trace().real / (6 * y)
        signed = w[:, 0] - w[:, 1]
        worst = np.maximum(worst, np.abs([signed.sum(), x @ signed, eta - order(a)]))
        low, high = 32, 33
        keep = (y < low**2) | (y > high**2)
        p, q = missing_band(h[0], RATIO, PHASE, y[keep], w[keep], (low, high), (a == 1).mean())
        assert p - 1e-9 <= order(a) <= q + 1e-9
        errors.append(q - p)
    print(f"{case:4s} max errors {worst}, max width {max(errors):.8g}")
    assert worst.max() < 1e-9


def masked(n):
    m = field("gp8")
    a = exchanged(n).reshape(-1, 2)
    k = periodic(m, Q, (n,) * 3)
    h = m.matrices(Q)
    lam, w = spectrum(k, a)
    eta = recover(h, RATIO, PHASE, lam, w)
    print(f"{2 * n**3} sites: eta={eta:.12f}, spectral support={np.sqrt(lam[[0, -1]])}")
    np.testing.assert_allclose(eta, order(a), atol=1e-9, rtol=0)
    for low, high in ((1, 25), (20, 25), (25, 30), (30, 31), (32, 33), (32, 37), (35, 40)):
        mask = (lam >= low**2) & (lam <= high**2)
        if not mask.any():
            continue
        band = (low, high)
        y, z = lam[~mask], w[~mask]
        naive = recover(h, RATIO, PHASE, y, z)
        p, q = missing_band(h, RATIO, PHASE, y, z, band, 0.5)
        print(
            f"{low:2d}-{high} THz  omitted {mask.sum():4d} modes, {w[mask].sum() / w.sum():9.5%}"
            f"  naive {naive:+.7f}  interval [{p:+.9f}, {q:+.9f}]"
        )
        assert p - 1e-9 <= eta <= q + 1e-9


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dense", action="store_true", help="also test 1,024 atoms")
    args = parser.parse_args()
    for case in FILES:
        direct_test(case)
    masked(4)
    if args.dense:
        masked(8)
