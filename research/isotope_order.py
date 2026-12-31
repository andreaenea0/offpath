"""Audit a frozen eight-atom spectrum and the order/correlation identities."""

import argparse

import numpy as np
from carbon import BASIS, HEAVY, field
from dfpt import direct, read

from offpath.isotope import (
    axial,
    bond_weights,
    fold,
    moments_from_pairs,
    order,
    periodic,
    unfold,
)

RATIO = 12 / HEAVY
TARGET = np.array([0, 8, 15]) / 16
POINTS = TARGET - np.array([[0, 0, 0], [0, 1, 0], [0, 0, 1], [0, 1, 1]])
Q = TARGET @ BASIS
CHAR = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]])
GRID = 32 + 0.005 * np.arange(1001)
FILES = {
    "NC": ("tp", "ncj", "nck", "ncl"),
    "PAW": ("pai", "paj", "pak", "pal"),
    "CG": ("pci", "pcj", "pck", "pcl"),
}


def blocks(case):
    runs = [read(c) for c in FILES[case]]
    scf = runs[0]["scf.in"]
    grid, cutoff, pp = (
        ("8 8 8", "80, ecutrho=320", "C.pbe-mt_gipaw.UPF")
        if case == "NC"
        else ("6 6 6", "55, ecutrho=440", "C.pbe-n-kjpaw_psl.0.1.UPF")
    )
    assert grid + " 0 0 0" in scf and "ecutwfc=" + cutoff in scf and pp in scf
    assert "celldm(1)=6.758272892926" in scf
    assert ('diagonalization="cg"' in scf) == (case == "CG")
    h = []
    for run, key, p in zip(runs, ("target", "my", "mz", "myz"), POINTS, strict=True):
        assert scf == run["scf.in"] and "tr2_ph=1.0d-12" in run[key + ".in"]
        t, d = direct(run, key)
        np.testing.assert_allclose(t, p, atol=1e-10, rtol=0)
        np.testing.assert_allclose(d[:3, :3], d[3:, 3:].conj(), atol=1e-9, rtol=0)
        h.append(d)
    return np.stack(h)


def texture(h):
    kernel = fold(h, CHAR)
    curves = []
    for pair in ((1, 2), (2, 1), (1, 1)):
        spins = CHAR[:, pair]
        assert order(spins) == 0
        z = unfold(kernel, spins, RATIO)
        curves.append(z.broaden(GRID, 0.25)[:, 1])
        np.testing.assert_allclose(z.moments()[1], 0, atol=1e-8)
        delta = axial(h[pair[0], :3, :3]) - axial(h[pair[1], :3, :3])
        np.testing.assert_allclose(
            z.moments()[0], ((1 - np.sqrt(RATIO)) / 2) ** 2 * delta, atol=1e-8
        )
        if pair == (1, 2):
            first = z
    a, b, c = curves
    np.testing.assert_allclose(a, -b, atol=1e-6, rtol=0)
    np.testing.assert_allclose(c, 0, atol=1e-6)
    return first, np.stack(curves)


def evaluate(case, h):
    z, curves = texture(h)
    v = curves[0]
    m = z.moments()[0, 1]
    passed = (
        0.080 < m < 0.125 and v.max() > 0.15 and v.min() < -0.18 and v.argmax() < v.argmin()
    )
    print(
        f"{case:3s} M={m:.8f} max={v.max():+.6f} at {GRID[v.argmax()]:.3f} "
        f"min={v.min():+.6f} at {GRID[v.argmin()]:.3f} passed={passed}"
    )
    return bool(passed)


def symmetry_repeat(h):
    """Combine the two independently requested sides of each y reflection."""
    u = h.copy()
    relative = []
    for i in (0, 2):
        rot = np.array([-1, 1, -1] * 2, dtype=complex)
        rot[3:] *= np.exp(1j * np.pi * POINTS[i, 2])
        # Twofold about y followed by time reversal, in the periodic gauge.
        reflected = rot[:, None] * h[i + 1].conj() * rot.conj()
        relative.append(np.linalg.norm(h[i] - reflected) / np.linalg.norm(h[i]))
        u[i] = (h[i] + reflected) / 2
        u[i + 1] = rot[:, None] * u[i].conj() * rot.conj()
    print(f"maximum reflection mismatch {max(relative):.5g}")
    return u


def random_checks():
    """Balanced isotope counts. Compare individual configurations, not a Born average."""
    rng = np.random.default_rng(20261231)
    m = field("gp8")
    scale = (1 - RATIO) * bond_weights(m, Q).sum(axis=0)[1]
    for n in (4, 8, 16, 32):
        for eta in (0.0, 0.5):
            nlight = int(n**3 * (1 + eta) / 2)
            a = np.where(np.arange(n**3) < nlight, 1, -1)
            errors = []
            for _ in range(64):
                t = np.stack([rng.permutation(a), -rng.permutation(a)], axis=-1)
                result = moments_from_pairs(m, Q, t.reshape(n, n, n, 2), RATIO)
                values = result[:2, 1] / scale
                assert abs(values[1] - eta) < 1e-11
                errors.append(values[0] - eta)
            print(
                f"{2 * n**3:5d} sites  eta={eta:.1f}  "
                f"rms={np.mean(np.square(errors)) ** 0.5:.6g}  max={np.max(np.abs(errors)):.6g}"
            )


def enumerate_cell(model, *, all_patterns=False):
    """Check all labels by dense eigensolves or a deterministic CI subset."""
    k = periodic(model, Q, (2, 2, 2))
    peak = 0.0
    neutral = 0.0
    n = 0
    values = []
    full = (1 - RATIO) * bond_weights(model, Q).sum(axis=0)[1]
    labels = (
        range(2**16)
        if all_patterns
        else np.random.default_rng(47).choice(2**16, 128, replace=False)
    )
    for code in labels:
        a = (1 - 2 * ((int(code) >> np.arange(16)) & 1)).reshape(8, 2)
        y = unfold(k, a, RATIO)
        exact = moments_from_pairs(model, Q, a.reshape(2, 2, 2, 2), RATIO)
        peak = max(peak, abs(y.moments() - exact).max())
        eta = order(a)
        value = y.moments()[0, 1] / full
        if eta == 0:
            neutral = max(neutral, abs(value))
        values.append([eta, value, y.moments()[1, 1] / full])
        n += 1
    print(
        f"16 sites, {n} labels. Max residual {peak:.3g} THz^2. Max neutral leakage {neutral:.8f}"
    )
    assert peak < 1e-8
    return np.array(values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--random", action="store_true", help="also test randomly permuted fixed-count cells"
    )
    parser.add_argument(
        "--all", action="store_true", help="diagonalise all 65,536 isotope arrangements"
    )
    args = parser.parse_args()
    outcomes = [evaluate(case, blocks(case)) for case in FILES]
    for case in ("NC", "PAW"):
        outcomes.append(evaluate(case + " mirrored", symmetry_repeat(blocks(case))))
    if args.random:
        random_checks()
    delta = np.max(abs(blocks("CG") - blocks("PAW")))
    print(f"PAW solver repeat: max matrix difference {delta:.8g} THz^2")
    if delta > 0.1:
        raise ArithmeticError("PAW repeat changed by more than 0.1 THz^2")
    enumerate_cell(field("gp8"), all_patterns=args.all)
    if not all(outcomes):
        raise AssertionError("at least one frozen prediction missed")
