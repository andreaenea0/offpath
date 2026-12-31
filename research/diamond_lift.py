"""Embed the two-phase obstruction in stable, finite-range diamond-symmetric lattices.

All coordinates here use the conventional cubic cell, with length a=1.
This is a constructive harmonic existence result. There is no carbon fit.
"""

from itertools import combinations

import numpy as np
from self_calibration import observe, recover
from two_phases import modal_sums, perturbation
from zone_directions import GENERIC, directions

from offpath.diamond import FCC, operations

Q0 = GENERIC
TAU = np.ones(3) / 4
EPSILON = 1 / 128
GROUP = np.stack([s * o for o, _, _ in operations() for s in (1, -1)])
SIGNS = GROUP.sum(axis=2).prod(axis=1)
SHIFTS = GROUP @ TAU - SIGNS[:, None] * TAU
PULL = np.stack([np.kron(np.eye(2)[::s], o.T) for o, s in zip(GROUP, SIGNS, strict=True)])


def springs(k):
    """Unit longitudinal springs on the four A-B and twelve like-site bonds."""
    v = np.vstack((np.zeros(3), FCC / 2))
    h = np.zeros((6, 6), complex)
    for x, y in combinations(v, 2):
        r = x - y
        term = abs(1 - np.exp(2j * np.pi * (k @ r))) ** 2 * np.outer(r, r) / (r @ r)
        h += np.kron(np.eye(2), term)
    for x in v:
        r = TAU - x
        row = np.r_[r, -np.exp(-2j * np.pi * (k @ x)) * r]
        h += np.outer(row.conj(), row) / (r @ r)
    return h


def pullbacks(k):
    """Pull a Bloch vector at k back to every O.T @ k in the periodic gauge."""
    u = PULL.astype(complex)
    u[:, 3:, :] *= np.exp(2j * np.pi * (SHIFTS @ k))[:, None, None]
    return u


def cardinal(points):
    d = points - Q0
    return np.prod(
        abs(np.exp(2j * np.pi * d[..., None] * np.arange(7)).mean(axis=-1)) ** 2, axis=-1
    )


def force(k, remainder):
    u = pullbacks(k)
    w = cardinal(k @ GROUP)
    orbit = u.conj().transpose(0, 2, 1) @ remainder @ u
    return EPSILON * springs(k) + np.einsum("i,ijk->jk", w, orbit)


def check():
    if len(np.unique((np.array([1, 2, 3]) @ GROUP) % 7, axis=0)) != 48:
        raise AssertionError("cardinal construction needs a free orbit modulo the cubic grid")
    phase = -2 * np.pi * (Q0 @ TAU)
    unit = directions(Q0)
    rng = np.random.default_rng(20261231)
    checks = rng.random((3, 3))
    worst = np.zeros(5)
    for first, second in combinations(phase + np.pi / 2 * np.arange(4), 2):
        v, a = perturbation(first, second)
        matches = []
        for s in (-1, 1):
            h = np.eye(6) + s * v
            target = np.linalg.inv(h)
            remainder = target - EPSILON * springs(Q0)
            assert np.linalg.eigvalsh(remainder)[0] > 0.25
            kernel = force(Q0, remainder)
            gamma = np.linalg.eigvalsh(force(np.zeros(3), remainder))
            np.testing.assert_allclose(gamma, [0] * 3 + [8 * EPSILON / 3] * 3, atol=1e-13)
            for k in checks:
                d = force(k, remainder)
                assert np.linalg.eigvalsh(d)[0] > 0
                u = pullbacks(k)
                images = np.stack([force(k @ o, remainder) for o in GROUP])
                covariance = u @ d @ u.conj().transpose(0, 2, 1)
                worst[:3] = np.maximum(
                    worst[:3],
                    [
                        abs(d.conj() - force(-k, remainder)).max(),
                        abs(images - covariance).max(),
                        abs(force(k + 1, remainder) - d).max(),
                    ],
                )
            observations = observe(kernel, np.array([[s, -s]]), phase, unit)
            parent, bulk, eta, *_ = recover(*observations, phase=phase)
            np.testing.assert_allclose(parent, h, atol=1e-12, rtol=0)
            np.testing.assert_allclose(bulk, 0.5, atol=1e-12, rtol=0)
            worst[3:] = np.maximum(worst[3:], [abs(kernel - target).max(), abs(eta - s)])
            matches.append(modal_sums(kernel, s, np.array([first, second]), a))
        (x, u, _), (y, w, _) = matches
        np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)
        for group in np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) > 1e-10) + 1):
            left, right = u[:, :, group], w[:, :, group]
            np.testing.assert_allclose(
                left @ left.conj().transpose(0, 2, 1),
                right @ right.conj().transpose(0, 2, 1),
                atol=1e-11,
                rtol=0,
            )
    print("12 parents, max errors (reality, covariance, periodicity, target, order)", worst)
    assert worst.max() < 1e-10


if __name__ == "__main__":
    check()
