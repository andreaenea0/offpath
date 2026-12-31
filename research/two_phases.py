"""Identical line spectra at any two fixed phases with opposite isotope order.

Check the construction of docs/two-phases.md by direct generalized eigensums.
All modes at one repeated eigenvalue contribute a single matrix residue.
"""

from itertools import combinations

import numpy as np
from isotope_order import RATIO
from scipy.linalg import eigh
from self_calibration import PHASE, observe, recover

from offpath.circular import projection


def perturbation(first, second):
    phi, delta = (first + second) / 2, (first - second) / 2
    r = (1 - RATIO) / (1 + RATIO)
    p = (1 - r) / 8
    a = np.hypot(r, p * np.sin(delta))
    skew = a * np.array([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
    diagonal = p * np.diag([1, 0, -1])
    d = -np.cos(delta) * diagonal + 1j * skew
    b = np.exp(1j * phi) * diagonal
    return np.block([[d, b], [b.conj(), d.conj()]]), a


def modal_sums(kernel, sign, angles, a):
    """Use complete displacement eigenvectors at light fractions (1,0) or (0,1)."""
    mass = np.repeat([1.0, 1 / RATIO][::sign], 3)
    lam, u = eigh(kernel, np.diag(mass))
    if lam[0] <= 0:
        raise ArithmeticError("nonpositive squared frequency")
    w = u[:3] + np.exp(1j * angles[:, None, None]) * u[3:]
    moments = np.stack([(w * lam**-p) @ w.conj().transpose(0, 2, 1) for p in (0, 1, 2)])
    signed = []
    for theta in angles:
        weights = abs(projection(theta) @ u) ** 2
        signed.append((weights[0] - weights[1]) @ (lam**-2))
    np.testing.assert_allclose(signed, -4 * (1 / RATIO - 1) * a, atol=1e-13, rtol=0)
    return lam, w, moments


def check():
    phases = PHASE + np.arange(4) * np.pi / 2
    pairs = [*combinations(phases, 2), (0.17, 1.03)]
    worst = np.zeros(3)
    for first, second in pairs:
        v, a = perturbation(first, second)
        third = first + (np.pi / 2 if np.isclose(np.cos(first - second), -1) else np.pi)
        angles = np.array([first, second, third])
        data = []
        for sign in (-1, 1):
            h = np.eye(6) + sign * v
            kernel = np.linalg.inv(h)
            data.append(modal_sums(kernel, sign, angles, a))
            # The ordinary three-phase inverse succeeds on each of the same parents.
            recovered, f, eta, *_ = recover(*observe(kernel, np.array([[sign, -sign]])))
            np.testing.assert_allclose(recovered, h, atol=1e-12, rtol=0)
            np.testing.assert_allclose([f, eta], [0.5, sign], atol=1e-12, rtol=0)

        (x, u, m), (y, w, n) = data
        errors = [abs(x - y).max(), 0.0, abs(m[:, :2] - n[:, :2]).max()]
        for group in np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) > 1e-10) + 1):
            left, right = u[:2, :, group], w[:2, :, group]
            residue = left @ left.conj().transpose(0, 2, 1) - right @ right.conj().transpose(
                0, 2, 1
            )
            errors[1] = max(errors[1], abs(residue).max())
        worst = np.maximum(worst, errors)
        if abs(m[1, 2] - n[1, 2]).max() < 1e-4:
            raise AssertionError("third phase did not separate the parents")
    print(
        f"{len(pairs)} phase pairs, max errors in squared frequencies, residues, moments: {worst}"
    )
    if not np.all(worst < 1e-12):
        raise AssertionError("line spectra must agree at the two selected phases")


if __name__ == "__main__":
    check()
