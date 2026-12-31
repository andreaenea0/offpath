"""First-shell parity from NV− spectra. Frequencies are in MHz, fields in tesla.

See docs/nv-parity.md for the sampling model and the failure controls. This
calculates weak-transition strengths, not fluorescence or charge dynamics.
"""

from functools import reduce
from itertools import permutations, product
from math import cos, pi, sin

import numpy as np

FIELD_T = 0.472
D_MHZ = 2870.0
GAMMA_E = 28024.95
GAMMA_C = 10.705
SPLITTING_MHZ = 131.14

# K. Rama Koteswara Rao & D. Suter, PRB 94, 060101(R) (2016), Table I.
# (xx, yy, zz, xz), with one common choice of the transverse x direction.
TENSORS = {
    1: (189.3, 128.4, 128.9, -24.1),
    2: (-189.3, 128.4, -128.9, 24.1),
    3: (-163.0, -128.4, 85.7, 99.3),
    4: (163.0, -128.4, -85.7, -99.3),
}
_TETRA = np.vstack([np.zeros(3, dtype=int), np.eye(3, dtype=int)])


def carrier(field_t=FIELD_T):
    """Unperturbed 0 → +1 frequency."""
    return D_MHZ + GAMMA_E * field_t


def _spin(d):
    """Dimensionless spin matrices, largest magnetic quantum number first."""
    j = (d - 1) / 2
    z = j - np.arange(d)
    raise_m = np.diag(np.sqrt(j * (j + 1) - z[1:] * (z[1:] + 1)), 1)
    return (raise_m + raise_m.T) / 2, (raise_m - raise_m.T) / 2j, np.diag(z)


def _embed(dims, site):
    return [
        reduce(np.kron, [op if i == site else np.eye(d) for i, d in enumerate(dims)])
        for op in _spin(dims[site])
    ]


def transitions(k, tensor=1, field_t=FIELD_T):
    """Return frequencies and conditional line areas, indexed by final, initial.

    The middle and upper bands must retain the m_s=0 and +1 characters.
    Normalization is per initial state, so optical selection between initial
    states can be varied independently of the conditional transition weights.
    """
    if not isinstance(k, (int, np.integer)) or not 0 <= k <= 3:
        raise ValueError("the first shell has zero to three spinful carbons")
    if tensor not in TENSORS or not np.isfinite(field_t):
        raise ValueError("expected a Table I tensor number and a finite axial field")
    return tensor_transitions(k, TENSORS[tensor], field_t)


def tensor_transitions(k, components, field_t):
    """Spin calculation at a specified (xx, yy, zz, xz) tensor in MHz."""
    xx, yy, zz, xz = components
    a = np.array([[xx, 0, xz], [0, yy, 0], [xz, 0, zz]])
    dims = [3] + [2] * k
    electron = _embed(dims, 0)
    sx, sy, sz = electron
    h = (D_MHZ * (sz @ sz) + GAMMA_E * field_t * sz).astype(complex)
    for j in range(k):
        nucleus = _embed(dims, j + 1)
        angle = j * 2 * pi / 3
        c, s = cos(angle), sin(angle)
        rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        coupling = rotation @ a @ rotation.T
        h -= GAMMA_C * field_t * nucleus[2]
        for u, v in product(range(3), repeat=2):
            h += coupling[u, v] * (electron[u] @ nucleus[v])

    energy, states = np.linalg.eigh(h)
    d = 2**k
    initial = states[:, d : 2 * d]
    final = states[:, 2 * d :]
    for block in (initial[d : 2 * d], final[:d]):
        if np.min(np.sum(abs(block) ** 2, axis=0)) < 0.99:
            raise ValueError("field outside the separated high-field branch")
    freq = energy[2 * d :, None] - energy[None, d : 2 * d]
    weights = abs(final.conj().T @ (sx + 1j * sy) @ initial) ** 2
    return freq, weights / weights.sum(axis=0)


def lines(k, tensor=1, field_t=FIELD_T):
    """Sorted (absolute frequency in MHz, area) with equal initial-state weights."""
    freq, weights = transitions(k, tensor, field_t)
    area = weights / weights.shape[1]
    return sorted(zip(freq.ravel().tolist(), area.ravel().tolist(), strict=True))


def score(offset, sigma=0.0, *, flat=True):
    """Evaluate the parity statistic after a common Gaussian convolution."""
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError("expected a finite nonnegative Gaussian standard deviation")
    x = 2 * pi * np.asarray(offset) / SPLITTING_MHZ
    width = 2 * pi * sigma / SPLITTING_MHZ
    fundamental = np.cos(x) * np.exp(-0.5 * width**2)
    if not flat:
        return fundamental
    third = np.cos(3 * x) * np.exp(-4.5 * width**2)
    return (9 * fundamental - third) / 8


def spin_bounds(probabilities, tensor=1, sigma=0.0, *, flat=True, field_t=FIELD_T):
    """Sharp range for mixtures diagonal in the initial energy eigenbasis.

    Each input row gives the detected fractions of centres with K = 0, 1, 2, 3.
    The two output columns minimize and maximize over spin populations at each K.
    """
    p = np.asarray(probabilities, dtype=float)
    if (
        p.ndim not in (1, 2)
        or p.shape[-1] != 4
        or np.any(p < 0)
        or not np.allclose(p.sum(axis=-1), 1, rtol=0, atol=1e-12)
    ):
        raise ValueError("expected a probability vector for the four shell counts")
    limits = []
    for k in range(4):
        freq, weights = transitions(k, tensor, field_t)
        signal = score(freq - carrier(field_t), sigma, flat=flat)
        conditional = (signal * weights).sum(axis=0)
        limits.append((conditional.min(), conditional.max()))
    return p @ limits


def shells(heavy, polarity, direction):
    """Count first-shell K and six third-shell L relative to each prospective N.

    heavy is the binary occupation on the N sublattice before substitution.
    Polarity +1 puts N on A, −1 on B. Each has four possible directions.
    """
    h = np.asarray(heavy)
    if h.ndim != 3 or not h.size or not np.isin(h, [0, 1]).all():
        raise ValueError("expected a nonempty binary primitive-cell grid")
    if polarity not in (-1, 1) or direction not in range(4):
        raise ValueError("expected polarity ±1 and direction 0, 1, 2 or 3")
    h = h.astype(int)
    shifts = polarity * (np.delete(_TETRA, direction, axis=0) - _TETRA[direction])

    def at(shift):
        return np.roll(h, -shift, axis=(0, 1, 2))

    k = sum(at(u) for u in shifts)
    ell = sum(at(u - v) for u, v in permutations(shifts, 2))
    return k, ell


def exchanged_shells(n=8):
    """Independently build the one_pair.py pattern in heavy-isotope coordinates."""
    if n < 4 or n % 2:
        raise ValueError("use an even repeat ≥4 to keep all six outer sites distinct")
    i, j, k = np.indices((n,) * 3)
    a = (i + k) % 2
    b = (i + j) % 2
    a[0, 0, 1] = 0
    b[0, 0, 0] = 1
    for polarity, heavy in ((1, a), (-1, b)):
        for direction in range(4):
            first, outer = shells(heavy, polarity, direction)
            yield polarity, direction, heavy, first, outer


def ideal_check(n=8):
    """Enumerate all directed probes, all spin signs and a correlated bath control."""
    m = n**3
    for k in range(4):
        offsets = [sum(signs) * SPLITTING_MHZ / 2 for signs in product([-1, 1], repeat=k)]
        np.testing.assert_allclose(score(offsets), (-1) ** k, rtol=0, atol=1e-14)
    a = [1, m // 2 + 1, m // 2 - 2, 0]
    for polarity, direction, heavy, k, ell in exchanged_shells(n):
        counts = np.bincount(k.ravel(), minlength=4)
        np.testing.assert_array_equal(counts, a[::polarity])
        delta, frequencies = np.unique(polarity * (ell - 2 * k), return_counts=True)
        np.testing.assert_array_equal(delta, [-1, 0, 2])
        np.testing.assert_array_equal(frequencies, [6, m - 9, 3])
        # A rare K=0 probe replaced a heavy atom, B's K=3 replaced a light one.
        assert heavy[(k == 0) | (k == 3)].item() == int(polarity == 1)
        if direction == 0:
            parity = (-1) ** k
            bath = parity * np.cos(pi * 14 / SPLITTING_MHZ) ** ell
            site = "A" if polarity == 1 else "B"
            print(
                f"N on {site}   K {counts}   parity {parity.mean():+.8f}   bath {bath.mean():+.8f}"
            )
    return np.array([a, a[::-1]]) / m


def check():
    p = ideal_check()
    print("first-shell spin model at 472 mT, worst across all four tensor assignments")
    for flat, sigma in [(False, 0), (True, 0), (True, 5), (True, 10)]:
        intervals = np.array([spin_bounds(p, t, sigma, flat=flat) for t in TENSORS])
        upper_a = intervals[:, 0, 1].max()
        lower_b = intervals[:, 1, 0].min()
        print(
            f"flat={flat!s:5}   σ={sigma:2} MHz   max A {upper_a:+.8f}   min B {lower_b:+.8f}"
        )
        assert upper_a < 0 and (lower_b > 0) == (flat and sigma < 10)


if __name__ == "__main__":
    check()
