"""Independent checks of dipolar traces, occupation degree and diamond geometry."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def hm(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import higher_moments

    return higher_moments


def spectral_line(points, field):
    """Spectral gaps and transition weights, using complex Pauli matrices."""
    n = len(points)
    v = np.asarray(field) / np.linalg.norm(field)
    spin = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]) / 2
    ops = [
        [np.kron(np.kron(np.eye(2**i), s), np.eye(2 ** (n - i - 1))) for s in spin]
        for i in range(n)
    ]
    h = np.zeros((2**n, 2**n), complex)
    for i, j in combinations(range(n), 2):
        r = np.subtract(points[i], points[j]) / np.sqrt(8)
        d = (1 - 3 * (v @ r) ** 2 / (r @ r)) / np.linalg.norm(r) ** 3
        h += d * sum(c * ops[i][k] @ ops[j][k] for k, c in enumerate([-0.5, -0.5, 1.0]))
    energies, u = np.linalg.eigh(h)
    intensities = abs(u.conj().T @ sum(s[0] for s in ops) @ u) ** 2
    gaps = energies[:, None] - energies
    return gaps, intensities * (4 / (n * len(h)))


def spectral_traces(points, field):
    if len(points) < 2:
        return np.zeros(3)
    gaps, weights = spectral_line(points, field)
    return np.array([len(points) * np.sum(weights * gaps**m) for m in (2, 4, 6)])


@pytest.mark.parametrize("direction", [(1, 0, 0), (1, 1, 1), (3, -4, 7)])
def test_spectator_and_exact_coefficients(hm, direction):
    # A fifth active spin couples to all four vertices. Its presence must
    # not change any fourth-order occupation coefficient through M6.
    expected = np.array(list(map(float, hm.weights(hm.TETRA, direction))))
    for spectator in [(), ((4, 4, 0),)]:
        total = np.zeros(3)
        for k in range(5):
            for subset in combinations(hm.TETRA, k):
                total += (-1) ** k * spectral_traces(subset + spectator, direction)
        np.testing.assert_allclose(total, expected, rtol=1e-10, atol=2e-10)


def test_extrema_and_unseen_directions(hm):
    hm.check()
    coeff = hm.angular_coefficients()
    assert tuple(65536 * c for c in coeff) == (
        144342,
        1658718,
        -8076591,
        1535274,
        14784120,
        168237162,
        859221999,
    )
    axis, face, body = Q(72171, 32768), Q(2503143, 2097152), Q(28593, 512)
    for n, value in zip(hm.DIRECTIONS, (axis, face, body), strict=True):
        assert hm.weights(hm.TETRA, n) == (0, 0, value)
    for field in [(-9, 2, 7), (3, -5, 2), (4, 4, -1), (0, -1, 8), (10**12, 10**11, 3)]:
        row = hm.basis(field)
        w = sum(u * v for u, v in zip(row, coeff, strict=True)) / row[0]
        assert face <= w <= body
        assert hm.weights(hm.TETRA, field) == (0, 0, w)


def test_path_degree_and_no_bridge():
    # Ignore all spin-axis restrictions, enumerating a superset of actual paths.
    n = 4
    paths = [(1 << i, ()) for i in range(n)]
    edges = [1 << i | 1 << j for i, j in combinations(range(n), 2)]
    for m in range(1, 4):
        paths = [
            (mask ^ (1 << k), path + (edge,))
            for mask, path in paths
            for edge in edges
            for k in range(n)
            if edge & (1 << k) and mask & (edge ^ (1 << k))
        ]
        groups = defaultdict(set)
        for mask, path in paths:
            groups[mask].add(tuple(sorted(path)))
        for group in groups.values():
            for left, right in combinations_with_replacement(group, 2):
                graph = left + right
                sites = 0
                for edge in graph:
                    sites |= edge
                assert sites.bit_count() <= m + 1
                for cut in range(1, 1 << (n - 1)):
                    if sites & cut and sites & ~cut:
                        assert sum(bool(e & cut and e & ~cut) for e in graph) >= 2


def test_true_and_empty_centres(hm):
    for base in [0, 1]:
        site = np.full(3, base)
        counts = [0, 0]
        residues = set()
        for delta in product([-1, 1], repeat=3):
            center = site + delta
            residues.add(tuple(center % 4))
            real = center.sum() % 4 == 3 * (1 - base)
            counts[int(real)] += 1
            vertices = [
                tuple(p)
                for d in product([-1, 1], repeat=3)
                if (p := center + d).sum() % 4 == 3 * base
            ]
            assert len(vertices) == 4 and tuple(site) in vertices
            assert hm.weights(vertices, (1, -2, 4)) == hm.weights(hm.TETRA, (1, -2, 4))
        assert counts == [4, 4] and len(residues) == 8
    for extra in [False, True]:
        plus = hm.packed_statistics((3, -2, 1), 101, 1, extra)
        minus = hm.packed_statistics((3, -2, 1), 101, -1, extra)
        assert plus[0] < Q(5, 8) < minus[0]
        assert plus[1] == -minus[1]
        assert (plus[1] == 0) == extra


@pytest.mark.parametrize(
    "name,number,forward,reverse",
    [
        ("bit", 32, [8, 0, 48, 0, 8], [0, 32, 0, 32, 0]),
        ("depleted_bit", 24, [16, 0, 48, 0, 0], [0, 48, 0, 16, 0]),
        ("enriched_bit", 40, [0, 0, 48, 0, 16], [0, 16, 0, 48, 0]),
    ],
)
def test_periodic_sites_and_inversion(hm, name, number, forward, reverse):
    occupation = getattr(hm, name)
    basis = 2 - 2 * np.eye(3, dtype=int)
    indices = np.array(list(product(range(4), repeat=3)))
    for sign, hist in [(1, forward), (-1, reverse)]:
        sites = {tuple(i): occupation(*(sign * i)) for i in indices}
        assert sum(sites.values()) == number
        # Find nearest vertices in real space, then reduce modulo periodic translations.
        offsets = np.array(list(product(range(-1, 2), repeat=3)))
        keep = ((offsets @ basis - 1) ** 2).sum(axis=1) == 3
        heavy = [sum(sites[tuple(j)] for j in (r + offsets[keep]) % 4) for r in indices]
        assert np.bincount(heavy, minlength=5).tolist() == hist
        assert tuple(hist) == hm.counts(sign < 0, occupation)

    # Diagonalize both finite windows independently, using site order in the host.
    window = np.array([r for r in product(range(-1, 2), repeat=3) if sum(map(abs, r)) <= 1])
    fids = []
    for sign in (1, -1):
        points = np.array([r for r in window if occupation(*(sign * r))]) @ basis
        gaps, weights = spectral_line(points, (3, -4, 2))
        assert weights.sum() == pytest.approx(1)
        fids.append([np.sum(weights * np.exp(2j * np.pi * t * gaps)) for t in (0.17, 1, 3.2)])
    np.testing.assert_allclose(*fids, atol=1e-12)


def test_sharp_inversion_mixtures(hm):
    fillings = (Q(0), Q(3, 16), Q(5, 16), Q(1))
    for p in [Q(i, 64) for i in range(1, 65)] + [Q(1, 10001), Q(10000, 10001)]:
        atoms, signal, (before, after) = hm.mixture(p)
        assert sum(atoms) == sum(signal) == 1
        assert all(isinstance(w, Q) and w >= 0 for w in atoms + signal)
        assert tuple(a * x for a, x in zip(atoms, fillings, strict=True)) == tuple(
            p * s for s in signal
        )
        assert before == 1 - Q(3, 8) * (atoms[1] + atoms[2])
        assert after == 1
        assert after - before == hm.inversion_gap(p) == min(2 * p, Q(3, 8), 6 * (1 - p) / 11)
    assert hm.mixture(Q(1, 2)) == (
        (0, 0, Q(8, 11), Q(3, 11)),
        (0, 0, Q(5, 11), Q(6, 11)),
        (Q(8, 11), 1),
    )
    assert hm.inversion_gap(0) == 0
    with pytest.raises(ValueError):
        hm.mixture(0)
    for p in (Q(-1, 17), Q(18, 17)):
        with pytest.raises(ValueError):
            hm.inversion_gap(p)
        with pytest.raises(ValueError):
            hm.mixture(p)
