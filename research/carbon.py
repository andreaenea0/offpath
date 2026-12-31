"""Replay the mass-only diamond experiment. All calculations here run offline."""

import gzip
from itertools import product

import numpy as np
from dfpt import RY_BOHR2, direct, mesh, read
from replication import DATA, harmonic, subset

from offpath import Model, from_phonopy
from offpath.diamond import FCC, SWAP, DiamondPlan, operations
from offpath.weyl import flux, locate, octahedron
from offpath.weyl_proof import certify

BASIS = FCC / 2
HEAVY = 13.00335483507
AB = (12, HEAVY)
BA = AB[::-1]
EQUAL = (12, 12)
SEEDS = {2: [0, 0.55, 0.88], 3: [0, 0.64, 0.82]}
CASES = ("mp-66", "gp", "gl", "gp8", "gp6")


def phonix():
    row = subset(1)["mp-66"]
    _, symbols, r, fc = harmonic(gzip.decompress((DATA / "mp-66.xml.gz").read_bytes()), row)
    assert list(symbols) == ["C", "C"]
    plan = DiamondPlan()
    phase = np.exp(2j * np.pi * plan.target.points @ r.T)
    d = np.einsum("qt,itjab->qiajb", phase, fc).reshape(-1, 6, 6)
    a = 2 * float(row["primitive_rows_angstrom"].split()[1])
    ph = plan.to_phonopy(d * RY_BOHR2, symbol="C", mass=12, lattice_constant=a)
    return from_phonopy(ph)


def weighted(d, order=AB):
    scale = np.repeat(np.sqrt(12 / np.asarray(order, float)), 3)
    return d * (scale[:, None] * scale)


def field(case):
    m = phonix() if case == "mp-66" else mesh(case)
    # The inversion identity is checked before any rounding.
    np.testing.assert_allclose(
        m.c, m.c.transpose(0, 2, 1)[:, SWAP, :][:, :, SWAP], rtol=0, atol=1e-10
    )
    # Make the finite input reproducible across FFT and Phonopy roundoff.
    c = np.round(m.c, 8)
    np.testing.assert_array_equal(c, c.transpose(0, 2, 1)[:, SWAP, :][:, :, SWAP])
    return Model(m.r, c)


def sum_rule(m):
    """Enforce the acoustic sum rule by an isotropic onsite shift."""
    g = m.matrices(np.zeros(3)).real
    residual = g[:3, :3] + g[:3, 3:]
    shift = np.trace(residual) / 3
    np.testing.assert_allclose(residual, np.eye(3) * shift, atol=1e-6, rtol=0)
    c = m.c.copy()
    c[np.all(m.r == 0, axis=1)] -= shift * np.eye(6)
    return Model(m.r, c), shift


def angular(d):
    """Cartesian angular momentum per phonon, in hbar, for isolated modes."""
    e, v = np.linalg.eigh(d)
    if np.min(e) <= 0 or np.min(np.diff(e)) < 1e-7:
        raise ValueError("use positive isolated modes")
    u = v.T.reshape(len(e), -1, 3)
    return np.sqrt(e), np.cross(u.conj(), u).imag.sum(axis=1)


def scalar_intensities(d, t, strengths):
    """Squared projected amplitudes for real scalar scattering weights."""
    _, v = np.linalg.eigh(d)
    G = np.array(list(product(range(-2, 3), repeat=3)))
    q = G[np.all((G - G[:, :1]) % 2 == 0, axis=1)] + t
    phase = np.exp(1j * np.pi * q.sum(axis=1) / 2)
    a, b = strengths
    return abs(a * (q @ v[:3].conj()) + b * phase[:, None] * (q @ v[3:].conj())) ** 2


def prediction(case):
    u = read(case)
    assert "8 8 8 0 0 0" in u["scf.in"] and "ecutwfc=80, ecutrho=320" in u["scf.in"]
    assert "tr2_ph=1.0d-12" in u["target.in"]
    a, pp = (3.576324, "C.pbe-mt_gipaw.UPF") if case == "tp" else (3.518980, "C.UPF")
    assert f"celldm(1)={a / 0.529177210903:.12f}" in u["scf.in"] and pp in u["scf.in"]
    t, d = direct(u, "target")
    np.testing.assert_allclose(t, [0, 8 / 16, 15 / 16], atol=1e-10)
    e, s = angular(weighted(d))
    rev, sp = angular(weighted(d, BA))
    _, zero = angular(d)
    np.testing.assert_allclose(e, rev, rtol=0, atol=1e-10)
    np.testing.assert_allclose(sp, -s, rtol=0, atol=1e-10)
    np.testing.assert_allclose(zero, 0, atol=1e-10)
    weights = (1.03, 0.86)
    left = scalar_intensities(weighted(d), t, weights)
    right = scalar_intensities(weighted(d, BA), t, weights[::-1])
    np.testing.assert_allclose(left, right, atol=1e-10, rtol=0)
    gap = min(e[3] - e[2], e[4] - e[3])
    ok = 29 < e[3] < 32 and gap > 0.8 and s[3, 1] > 0.70 and s[3, 2] < -0.20
    print(f"{case}  nu={e[3]:.6f}  gap={gap:.6f}  ell={s[3].round(6)}  passed={ok}")
    return bool(ok)


def surfaces(case, band):
    """The center and all six vertices are individual ph.x requests."""
    rotation = np.eye(3)
    if case == "q4":
        bundle = read(case)
        prefix, step, center = ("a" if band == 2 else "b"), 0.010, "2"
    elif case == "fine":
        bundle = {}
        assert band == 3
        for axis in "xwyz":
            part = read("h" + axis)
            assert part["scf.in"] == read("f6")["scf.in"]
            bundle.update(part)
        prefix, step, center = "hb", 0.005, "c"
        rotation[1:, 1:] = np.array([[1, 1], [-1, 1]]) / np.sqrt(2)
    else:
        bundle = {}
        name = "f" if band == 2 else "g"
        for axis in "xyz":
            part = read(name + axis)
            assert part["scf.in"] == read("f6")["scf.in"]
            bundle.update(part)
        prefix, step, center = ("fa", 0.012, "c") if band == 2 else ("fb", 0.014, "c")
    t, d = direct(bundle, prefix + center)
    xyz, faces = octahedron()
    points, vertices = zip(*(direct(bundle, prefix + k) for k in "x0uvrl"))
    np.testing.assert_allclose(points, t + step * xyz @ rotation, atol=1e-9, rtol=0)
    return t, d, np.stack(vertices), faces


def stencil(case, band):
    t, d, vertices, faces = surfaces(case, band)

    def gap(a):
        return np.diff(np.sqrt(np.linalg.eigvalsh(weighted(a))), axis=-1)[..., band - 1]

    result = [flux(weighted(vertices, order), faces, band) for order in (AB, BA, EQUAL)]
    z = 2 * band - 5
    np.testing.assert_allclose([r[0] for r in result], [z, -z, 0], atol=1e-9)
    print(
        f"{case}  {band}  {t}  center={gap(d):.6f}  min_shell={gap(vertices).min():.6f}  "
        f"C={result[0][0]:+.3f}  link={result[0][1]:.5f}  phase={result[0][2]:.5f}"
    )


def orbit(h, node, *, verbose=False):
    """Certify each rotated copy separately, even for rounded data."""
    total = 0
    bounds = []
    for op, _, _ in operations():
        x = locate(h, op @ node.point, node.band, basis=BASIS)
        proof = certify(h, x, basis=BASIS)
        if verbose:
            print(proof)
        assert proof.chirality == node.chirality * round(np.linalg.det(op))
        assert x.eigenvalue > proof.radii[3]
        # All rotations land in disjoint open sectors of the first BZ.
        u, v, w = op.T @ x.point
        assert max(proof.radii[:3]) < 1e-6 and abs(u) < 1e-5
        assert 0.51 < v < 0.70 and 0.72 < w < 0.94 and v + w < 1.49
        bounds.append(proof.contraction_bound)
        total += proof.chirality
    assert len(bounds) == 24 and total == 0
    return max(bounds)


def crossing(m, band, *, verbose=False, full=False):
    h = Model(m.r, weighted(m.c))
    node = locate(h, SEEDS[band], band, basis=BASIS)
    proof = certify(h, node, basis=BASIS)
    assert proof.chirality == node.chirality == 2 * band - 5
    assert proof.cone == ("I" if node.tilt < 1 else "II")
    assert node.eigenvalue > proof.radii[3]
    bound = orbit(h, node, verbose=verbose) if full else proof.contraction_bound
    if verbose and not full:
        print(proof)
    if not verbose:
        x, y, z = node.point
        print(
            f" {band}  {x:+.2e} {y:.7f} {z:.7f}  {np.sqrt(node.eigenvalue):.5f}  "
            f"C={proof.chirality:+d}  tilt={node.tilt:.6f}  {proof.cone:2s}  bound={bound:.5f}"
        )
    # Separate numerical check on two surface radii, at two resolutions.
    for depth, radius in product((2, 3), (0.006, 0.018)):
        v, f = octahedron(depth)
        a = h.matrices((node.point + radius * v) @ BASIS)
        charge, link, phase = flux(a, f, band)
        assert abs(charge - proof.chirality) < 1e-9 and link > 0.25 and phase < 2
    return node


def middle_gap(m, node):
    """Cauchy interlacing restricts a closure even for arbitrary AB coupling."""
    d = m.matrices(node.point @ BASIS)
    a, _, b = np.linalg.eigvalsh(d[:3, :3])
    ratio = 12 / HEAVY
    assert a > 0 and a <= node.eigenvalue <= ratio * b
    scalar = np.trace(d[:3, :3]).real / 3
    print(
        f" A condition number={b / a:.6f}  isotropic gap bound={(1 - ratio) * scalar:.5f} THz^2"
    )


def replay(*, full=False, verbose=False):
    if not __debug__:
        raise RuntimeError("run replay without -O so validation checks remain active")
    print("Fixed angular momentum prediction")
    outcomes = [prediction(case) for case in ("tp", "tl")]
    print("Direct DFPT")
    for case, band in product(("q4", "f6"), SEEDS):
        stencil(case, band)
    stencil("fine", 3)
    print("Local proofs, in conventional 2pi/a coordinates and THz")
    for case in CASES:
        m = field(case)
        corrected, shift = sum_rule(m)
        print(f"{case}  raw")
        for band in SEEDS:
            node = crossing(m, band, full=full, verbose=verbose)
            if band == 3:
                middle_gap(m, node)
        print(f"{case}  onsite correction {-shift:+.7f} THz^2")
        for band in SEEDS:
            crossing(corrected, band, verbose=verbose)
    if not all(outcomes):
        raise AssertionError("prospective transfer target missed")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stars", action="store_true", help="verify each of the 48 raw roots in each field"
    )
    parser.add_argument(
        "--boxes", action="store_true", help="print centers, radii and contraction bounds"
    )
    args = parser.parse_args()
    replay(full=args.stars, verbose=args.boxes)
