"""Synthetic RF transition weights for one intact NV-neighbour tetrahedron.

All positions in a/4 from nitrogen, energies in MHz, fields in mT. No ODMR
contrast or pulse dynamics are assumed. See docs/nv-feasibility.md for limits.
"""

import argparse
import hashlib
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
from nv_parity import _embed, _spin
from probe_radius import N, distance, intact, neighbours, patch

SOURCE = "https://ivadygroup.elte.hu/hyperfine/nv/nv-2.txt"
DIGEST = "1304466103f5ce960d6f3de94d68ca0ef096ba13f64148a2bdbd297bbda57e19"
UNIT = 3.567 / 4
FRAME = np.array([[0, 1, -1], [2, -1, -1], [-1, -1, -1]]) / np.sqrt([[2], [6], [3]])
ACTIONS = [(p, FRAME @ np.eye(3)[list(p)] @ FRAME.T) for p in permutations(range(3))]
# C3v averages of Takács & Ivády NV-2 (30 Dec 2023), not fitted to spectra.
# For each representative, upper triangle in order xx, xy, xz, yy, yz, zz.
SEEDS = {
    (0, 2, 2): (109.917479, 0.0, 0.0, 187.347439, 25.481971, 117.99513),
    (-1, -1, 1): (-0.063163, 0.222677, -0.46073, -0.320289, -0.266003, 0.611175),
    (-1, 1, 3): (-5.377433, 1.327492, -0.654025, -5.904212, -0.618264, -6.99597),
    (1, 3, 3): (-10.374897, 0.0, 0.0, -9.974084, 0.814522, -8.842839),
    (-2, 0, 2): (3.123657, 0.203384, -0.27915, 3.353789, -0.728547, 4.406206),
    (0, 0, 4): (2.702383, 0.024404, 0.151622, 2.674204, 0.087539, 1.050188),
    (2, 2, 4): (3.807551, -0.403703, 0.780518, 4.273707, 0.450633, 4.244973),
    (-3, 1, 1): (-0.839496, 0.0, 0.0, -0.443077, -0.397714, -0.267984),
    (1, 1, 5): (-0.780369, 0.225952, 0.449493, -1.041276, 0.259515, -1.089237),
    (-2, -2, 0): (-0.1449, 0.009216, -0.13213, -0.155542, -0.076285, 0.305363),
    (-2, 2, 4): (13.002146, 0.311083, -0.009992, 18.083561, 1.618227, 13.378612),
    (0, 4, 4): (11.580348, 0.0, 0.0, 16.18968, 1.87958, 12.622445),
}
SITES = sorted(patch(19))
TARGET = sorted(neighbours((1, 3, 3)))
EXTRAS = sorted(set(SITES) - set(TARGET))
FIELD = (0.0, 3.0, 40.0)
CENTRES = np.array([112.35, 12.943, 4.696, 115.0])
WIDTHS = np.array([2.0, 0.14, 0.071, 25.0])
GE, GN, GC = 28.02495, -0.004316, 0.010705
AN = np.diag([3.65, 3.65, 3.03])


def permute(x, p):
    return tuple(x[i] for i in p)


def verify(path):
    """Match ideal coordinates to relaxed positions, then average in a common frame."""
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError(f"expected NV-2, 30 December 2023, from {SOURCE}")
    data = np.loadtxt(path)
    assert data.shape == (19924, 11)
    assert (data[:, 0] == np.arange(1, len(data) + 1)).all()
    ids = {}
    raw = {}
    for x in SITES:
        d = np.linalg.norm(data[:, 2:5] - UNIT * (FRAME @ x), axis=1)
        i, j = np.argsort(d)[:2]
        assert d[i] < 0.23 and d[j] > 1.33
        ids[x] = int(i + 1)
        raw[x] = data[i, 5:][[[0, 3, 4], [3, 1, 5], [4, 5, 2]]]
    assert set(ids.values()) == set(range(2, 47))
    assert np.flatnonzero(
        np.linalg.norm(data[46:, 2:5] - UNIT * (FRAME @ np.ones(3)), axis=1) < 4.2
    ).tolist() == [2798 - 47]
    for x, seed in SEEDS.items():
        avg = np.mean([r.T @ raw[permute(x, p)] @ r for p, r in ACTIONS], axis=0)
        np.testing.assert_allclose(avg[np.triu_indices(3)], seed, rtol=0, atol=5e-7)
        print(x, "source indices", sorted({ids[permute(x, p)] for p, _ in ACTIONS}))
    return raw


@lru_cache(None)
def tensor(site):
    """Restore symmetry also for rounded entries fixed by a mirror."""
    x = tuple(sorted(site))
    a = np.array(SEEDS[x])[[[0, 1, 2], [1, 3, 4], [2, 4, 5]]]
    return np.mean([r @ a @ r.T for p, r in ACTIONS if permute(x, p) == site], axis=0)


@lru_cache(None)
def operators(n):
    """Electron and nuclear operators in their separate tensor factors."""
    return np.array(_spin(3)), np.array([_embed([2] * n, i) for i in range(n)])


def dipole(x, y, gx, gy):
    """Bare magnetic dipole tensor in MHz, using ideal nuclear coordinates."""
    r = UNIT * (FRAME @ np.subtract(x, y))
    d = np.linalg.norm(r)
    # gamma/(2 pi) in MHz/mT, distance in Å. Net conversion (1e9)^2 * 1e30 / 1e6.
    return (
        1e-7 * 6.62607015e-34 * 1e42 * gx * gy * (np.eye(3) - 3 * np.outer(r, r) / d**2) / d**3
    )


def hamiltonian(sites, field=FIELD, *, couplings=tensor):
    """One electron, one 15N and a specified subset of 13C sites."""
    if len(set(sites)) != len(sites) or not set(sites) <= set(SITES) or len(sites) > 5:
        raise ValueError("use at most five distinct carbons within the model patch")
    xyz = [N, *sites]
    g = [GN] + [GC] * len(sites)
    electron, nuclei = operators(len(xyz))
    moment = np.einsum("i,ijkl->jkl", g, nuclei)
    bath = -np.einsum("i,ijk->jk", field, moment)
    for i, j in combinations(range(len(xyz)), 2):
        a = dipole(xyz[i], xyz[j], g[i], g[j])
        bath += np.einsum("ab,aik,bkj->ij", a, nuclei[i], nuclei[j], optimize=True)
    hf = [AN] + [couplings(x) for x in sites]
    hyperfine = np.einsum("iab,ibkl->akl", hf, nuclei)
    eye = np.eye(len(bath))
    sz = electron[2]
    h = np.kron(2870 * (sz @ sz), eye) + np.kron(np.eye(3), bath)
    for b, s, a in zip(field, electron, hyperfine, strict=True):
        h += np.kron(s, a + GE * b * eye)
    rf = np.kron(GE * electron[0], eye) - np.kron(np.eye(3), moment[0])
    return h, rf


def transitions(sites, field=FIELD, *, couplings=tensor):
    """Symmetrized spectral weights, uniform trace within the m_s ~ -1 manifold."""
    h, rf = hamiltonian(sites, field, couplings=couplings)
    e, u = np.linalg.eigh(h)
    d = len(e) // 3
    e, u = e[d : 2 * d], u[:, d : 2 * d]
    if np.min(np.sum(abs(u[-d:]) ** 2, axis=0)) < 0.93:
        raise ValueError("middle energy band lost its m_s = -1 character")
    i, j = np.triu_indices(d, 1)
    return e[j] - e[i], (2 / d) * abs((u.conj().T @ rf @ u)[i, j]) ** 2


def weights(spectrum, padding=0.0):
    freq, strength = spectrum
    return (abs(freq - CENTRES[:, None]) <= (WIDTHS + padding)[:, None]) @ strength


def calibration():
    # The broad guard and the narrow first band share their calibrating site.
    sites = [*TARGET[:3], TARGET[0]]
    return np.array([weights(transitions([s]))[i] for i, s in enumerate(sites)])


def cases():
    for mask in product((False, True), repeat=4):
        patch_sites = [x for x, heavy in zip(TARGET, mask, strict=True) if heavy]
        for extra in [None, *EXTRAS]:
            sites = patch_sites if extra is None else patch_sites + [extra]
            yield sites, np.array([mask[0], mask[1], sum(mask[2:])], dtype=int)


def margins(areas, truth):
    """Signed distances to the thresholds of the count decision tree."""
    x, y, z, guard = areas
    a, b, c = truth
    return np.array(
        [
            max(x - 0.5, guard - 2.5) * (2 * a - 1),
            (y - 0.5) * (2 * b - 1),
            0.5 - abs(z - c),
        ]
    )


def decode(areas):
    """Recover two binary labels and one multiplicity from normalized weights."""
    x, y, z, guard = areas
    return np.array([x > 0.5 or guard > 2.5, y > 0.5, round(z)], dtype=int)


def lorentzian(spectrum, max_fwhm):
    """Bounds with independent Lorentzian FWHM from zero to max_fwhm (MHz)."""
    if not np.isfinite(max_fwhm) or max_fwhm <= 0:
        raise ValueError("the linewidth bound must be positive")
    freq, strength = spectrum
    r = WIDTHS[:, None]
    d = abs(freq - CENTRES[:, None])
    q = (d - r) * (d + r)
    h = max_fwhm / 2
    # Inside, the minimum is at h. Outside, the stationary point is sqrt(q).
    peak = np.where(q > 0, np.minimum(h, np.sqrt(np.maximum(q, 0))), h)
    lo = np.where(q <= 0, np.arctan2(2 * r * h, q + h**2) / np.pi, 0)
    hi = np.where(q <= 0, 1, np.arctan2(2 * r * peak, q + peak**2) / np.pi)
    return lo @ strength, hi @ strength


def survey(shifts=(0.0, 0.020, 0.030), *, widths=(), couplings=tensor):
    """Inner/outer interval calculation, retaining each spin configuration."""
    scale = calibration()
    rows = []
    for sites, truth in cases():
        spec = transitions(sites, couplings=couplings)
        bounds = [(weights(spec, -v), weights(spec, v)) for v in shifts]
        bounds.extend(lorentzian(spec, w) for w in widths)
        rows.append(
            [
                np.minimum(margins(lo / scale, truth), margins(hi / scale, truth))
                for lo, hi in bounds
            ]
        )
    return np.array(rows)


def separation():
    """Nearest other one-carbon transition to a target single-carbon doublet."""
    outsiders = np.concatenate([transitions([site])[0] for site in EXTRAS])
    for i, site in enumerate(TARGET[:3]):
        freq, _ = transitions([site])
        pair = freq[np.abs(freq - CENTRES[i]) <= WIDTHS[i]]
        assert len(pair) == 2
        yield site, pair, np.min(abs(outsiders[:, None] - pair))


def check(raw=None):
    print("intact examples", len(intact(SITES)), "chosen", TARGET)
    for x in SEEDS:
        print("representative", x, "d²", distance(x), "||A_z||", np.linalg.norm(tensor(x)[2]))
    for site, pair, gap in separation():
        print(site, "single-carbon lines", pair, "nearest spectator gap", gap)
    scale = calibration()
    print("single-site normalizers", scale)
    table = survey(widths=[0.02, 0.05])
    assert table.shape == (672, 5, 3) and np.min(table[:, 1]) > 0.18 and np.min(table[:, 2]) < 0
    names = ["shift 0", "shift .02", "shift .03", "Lorentzian .02", "Lorentzian .05"]
    for name, slack in zip(names, table.transpose(1, 0, 2), strict=True):
        print(
            name,
            "worst slack",
            slack.min(0),
            "unresolved",
            np.count_nonzero(slack.min(1) <= 0),
        )
    if raw is not None:
        print(
            "unaveraged input, 20 kHz slack",
            survey([0.02], couplings=raw.__getitem__).min((0, 1)),
        )
    for sites in [[TARGET[0], (2, 0, 2)], [(2, 0, 2), (2, 2, 0), TARGET[2]], TARGET[1:3]]:
        norm = weights(transitions(sites)) / scale
        print(sites, "weights", norm, "inferred count", decode(norm).sum())

    def scaled(site):
        return tensor(site) * (1.02 if site == TARGET[1] else 1)

    norm = weights(transitions(TARGET[1:3], couplings=scaled)) / scale
    print("2% perturbation", norm, "inferred count", decode(norm).sum())
    for p in (0.011, 0.25, 0.5):
        print("iid p", p, "coverage", (1 - p) ** 41 + 41 * p * (1 - p) ** 40)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset", type=Path, help=f"check the rounded tensors against {SOURCE}"
    )
    args = parser.parse_args()
    check(verify(args.dataset) if args.dataset else None)
