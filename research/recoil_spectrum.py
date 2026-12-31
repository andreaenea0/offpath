"""Finite-temperature interference check in a coupled anharmonic dimer.

Use dimensionless hbar=k_B=1. The probe acts on ionic positions directly.
This independent quadrature test includes both energy-transfer signs.
It does not model the electronic density or a beamline.
"""

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal

MASS = np.array([1.0, 13.00335483507 / 12])
OMEGA = np.array([1.0, np.sqrt(2)])
TEMP = 0.65
G = 0.9
ORIGINS = np.array([0.0, np.pi / (2 * G)])


def grid(n, mass, basis):
    """Hermite discrete variable representation of position and kinetic energy."""
    levels = np.arange(n) + 0.5
    x, u = eigh_tridiagonal(np.zeros(n), np.sqrt(np.arange(1, n) / (2 * mass * basis)))
    kinetic = u.T @ ((basis * levels)[:, None] * u)
    kinetic -= np.diag(mass * basis**2 * x**2 / 2)
    return x, kinetic


def dimer(n, harmonic=False):
    """Two unequal masses in traps. The quartic terms confine the skew potential."""
    basis = OMEGA if harmonic else np.array([1.6, 1.8])
    (a, ka), (b, kb) = [grid(n, m, w) for m, w in zip(MASS, basis, strict=True)]
    x, y = np.meshgrid(a, b, indexing="ij")
    potential = 0.5 * (MASS[0] * x**2 + MASS[1] * OMEGA[1] ** 2 * y**2)
    if not harmonic:
        potential += 0.19 * (x - y) ** 2 + 0.12 * x**3 - 0.08 * y**3
        potential += 0.025 * (x**4 + y**4) + 0.04 * x**2 * y**2
    h = np.kron(ka, np.eye(n)) + np.kron(np.eye(n), kb) + np.diag(potential.ravel())
    e, v = eigh(h, driver="evd")
    prob = np.exp(-(e - e[0]) / TEMP)
    positions = np.stack((x.ravel(), y.ravel()), axis=1) + ORIGINS
    return e, v, prob / prob.sum(), positions


def moments(state, q1, q2):
    """Cycle four positive spectra before forming the complex energy moment."""
    e, v, prob, positions = state
    energy = e[:, None] - e[None, :]
    # Matrix entry (m,n) describes a transition out of thermally occupied n.
    amp = []
    for q in (q1, q2):
        probe = np.exp(1j * q * positions).sum(axis=1)
        amp.append(v.T @ (probe[:, None] * v))
    intensity = [abs(amp[0] + z * amp[1]) ** 2 for z in (1, 1j, -1, -1j)]
    a, b, c, d = intensity
    cross = (a - c + 1j * (b - d)) / 4
    np.testing.assert_allclose(cross, amp[0] * amp[1].conj(), atol=1e-14, rtol=0)
    scale = 0.5 * q1 * q2 * (1 / MASS).sum()
    terms = energy * cross * prob[None, :] / scale
    density = np.square(v) @ prob
    target = density @ np.exp(1j * (q1 - q2) * positions) @ (1 / MASS) / (1 / MASS).sum()
    full = terms.sum()
    plus = energy > 0
    loss = terms[plus].sum()
    # With real eigenstates, the gain side can also be restored by detailed balance.
    balance = terms[plus] @ (-np.expm1(-energy[plus] / TEMP))
    np.testing.assert_allclose(balance, full, atol=1e-12, rtol=0)
    # A relative gain mismatch on just the first exposure leaks diagonal signal.
    leakage = 1e-4 * (energy * a * prob[None, :]).sum() / (4 * scale)
    return target, full, loss, leakage, energy, terms


def harmonic_control():
    """Compare with exact Gaussian factors and isolate the fundamental peaks."""
    q1, q2 = 1.7, 0.8
    target, full, _, _, energy, terms = moments(dimer(24, harmonic=True), q1, q2)
    variance = 1 / (2 * MASS * OMEGA * np.tanh(OMEGA / (2 * TEMP)))
    phase = np.exp(1j * G * ORIGINS) / MASS

    def gaussian(squared):
        return phase @ np.exp(-squared * variance / 2) / (1 / MASS).sum()

    exact = gaussian(G**2)
    one = gaussian(q1**2 + q2**2)
    # At finite T, transitions with net energy +/-omega include higher-order terms.
    peaks = np.isclose(abs(energy), OMEGA[0], rtol=0, atol=1e-9)
    peaks |= np.isclose(abs(energy), OMEGA[1], rtol=0, atol=1e-9)
    err = abs(one - exact) / abs(exact)
    trunc = abs(terms[peaks].sum() - exact) / abs(exact)
    np.testing.assert_allclose([full, target], exact, atol=1e-10, rtol=0)
    assert err > 0.54 and trunc > 0.52
    print(f"Harmonic residual={abs(full - exact):.3g}, one-phonon={err:.4%}, peaks={trunc:.4%}")


def check():
    history = []
    for n in (12, 16, 20, 24):
        state = dimer(n)
        run = []
        for q1, q2 in ((1.7, 0.8), (0.6, -0.3)):
            target, full, loss, leakage, energy, terms = moments(state, q1, q2)
            run.append([target, full])
            if n == 24:
                trunc = abs(terms[abs(energy) < 2].sum() - full) / abs(full)
                raw = abs(loss - full) / abs(full)
                assert raw > 0.06 and trunc > 0.04 and abs(leakage) > 1e-5
                print(
                    f"q=({q1},{q2}) full={full:.10f}, loss alone={raw:.4%}, "
                    f"window={trunc:.4%}, 100 ppm imbalance gives |shift|={abs(leakage):.3g}"
                )
        values = np.array(run)
        history.append(values)
        print(f"n={n} max residual {abs(values[:, 0] - values[:, 1]).max():.3g}")
    # Separate basis convergence, sum-rule closure, probe independence and orientation.
    np.testing.assert_allclose(history[-1], history[-2], atol=1e-8, rtol=0)
    np.testing.assert_allclose(values, values[0, 0], atol=1e-10, rtol=0)
    swapped = moments(state, 0.8, 1.7)[1]
    np.testing.assert_allclose(swapped, values[0, 1].conj(), atol=1e-12, rtol=0)
    harmonic_control()


if __name__ == "__main__":
    check()
