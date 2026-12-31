"""Elastic-limit kinematics for the rigid-ion cross moment.

Incident energy from Fukui et al. (10.1107/S0909049508023248). Diamond
lattice constant and illustrative isotropic displacement parameter from
Bindzus et al. (10.1107/S2053273313026600). These are separate inputs.
No beamline acceptance, dynamical reflectivity or counting rate is inferred.
"""

from itertools import product

import numpy as np

ENERGY = 21.747  # keV
K = ENERGY / 1.973269804  # inverse angstrom, using hbar*c in keV angstrom
A = 3.566606  # angstrom
U = 0.00181  # square angstrom


def families():
    """Group signed transfers by sorted absolute indices. Omit the origin."""
    counts = {}
    for h in product(range(-8, 9), repeat=3):
        n = sum(i * i for i in h)
        odd = n <= 75 and all(i % 2 for i in h)
        even = 0 < n <= 72 and all(i % 2 == 0 for i in h) and sum(h) % 4 == 0
        if odd or even:
            key = tuple(sorted(map(abs, h), reverse=True))
            counts[key] = counts.get(key, 0) + 1
    return counts


def geometry(g, beta):
    """Match |Q1|² = |Q2|² = beta |G|² with G along lab z, sigma along y."""
    if not 0 < g < 2 * K:
        raise ValueError("outside the open Bragg range")
    p = np.sqrt(K**2 - (g / 2) ** 2)
    c = (2 * K**2 - beta * g**2) / (2 * K * p)
    if abs(c) > 1:
        raise ValueError("no matched outgoing direction")
    incident = np.array([[p, 0, g / 2], [p, 0, -g / 2]])
    outgoing = np.array([c, np.sqrt(1 - c**2), 0])
    q = incident - K * outgoing
    np.testing.assert_allclose(np.linalg.norm(incident, axis=1), K, rtol=1e-14)
    np.testing.assert_allclose(q[0] - q[1], [0, 0, g], atol=1e-13)
    np.testing.assert_allclose(np.sum(q**2, axis=1), beta * g**2, rtol=1e-13)
    # Sum over both transverse outgoing polarisations for a common incident sigma.
    pol = 1 - outgoing[1] ** 2
    dot = q[0] @ q[1] / (beta * g**2)
    np.testing.assert_allclose(dot, 1 - 0.5 / beta, atol=1e-13)
    return abs(dot) * pol, beta, np.degrees(np.arccos(c)), pol, q


def attenuation(q):
    """One-phonon and complete first-moment factors in the isotropic Gaussian model."""
    one = np.exp(-0.5 * U * np.sum(q**2))
    full = np.exp(-0.5 * U * np.sum((q[0] - q[1]) ** 2))
    np.testing.assert_allclose(one / full, np.exp(-U * (q[0] @ q[1])), atol=1e-14)
    return one, full


def check():
    counts = families()
    assert len(counts) == 24 and (2, 0, 0) not in counts
    assert sum(counts.values()) == 536
    assert sum(n for h, n in counts.items() if h[0] % 2) == 360
    print(f"{len(counts)} families, {sum(counts.values())} signed G, 2k={2 * K:.6f} 1/A")
    print(f"Bragg limit h²+k²+l² <= {(K * A / np.pi) ** 2:.6f}")
    print("hkl  |G|/A^-1 thetaB/deg beta alpha/deg sigma  geom  D1*D2   DG    loss")
    results = []
    for h in sorted(counts, key=lambda x: (sum(i * i for i in x), x)):
        g = np.linalg.norm(h) * (2 * np.pi / A)
        theta = np.degrees(np.arcsin(g / (2 * K)))
        # Retain the largest geometric product from a finite menu, not a flux optimum.
        geom, beta, angle, pol, q = max(geometry(g, b) for b in (0.75, 1.0, 1.5))
        one, full = attenuation(q)
        results.append((geom, 1 - one / full))
        print(
            f"{''.join(map(str, h))} {g:9.5f} {theta:9.4f} {beta:4.2f} {angle:9.4f}"
            f" {pol:.4f} {geom:.4f}  {one:.5f} {full:.5f} {1 - one / full:7.3%}"
        )
    assert min(x for x, _ in results) > 0.08
    assert max(y for _, y in results) > 0.34

    # A perfectly allowed 111 reflection with zero projected recoil.
    geom, _, angle, pol, _ = geometry(np.sqrt(3) * 2 * np.pi / A, 0.5)
    assert pol > 0.9 and geom < 1e-13
    print(f"111 null: alpha={angle:.6f} deg, sigma={pol:.6f}, geom={geom:.3g}")


if __name__ == "__main__":
    check()
