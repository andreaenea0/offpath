"""Generalized eigensolve in the physical Bloch gauge on an odd carbon repeat."""

import numpy as np
from carbon import BASIS, HEAVY, field
from scipy.linalg import eigh

from offpath.circular import missing_band, projection, recover

SHAPE = (3, 3, 5)
RATIO = 12 / HEAVY
Q_STAR = np.array([0, 8, 15]) / 16


def assemble(model, shape, q):
    """Put the Bloch phase only on bonds crossing a supercell boundary."""
    n = np.prod(shape)
    cells = np.indices(shape).reshape(3, n).T
    h = np.zeros((n, 6, n, 6), complex)
    for i, origin in enumerate(cells):
        target = model.r + origin
        image = target % shape
        index = np.ravel_multi_index(image.T, shape)
        phase = np.exp(2j * np.pi * ((target - image) @ (BASIS @ q)))
        np.add.at(h[i].transpose(1, 0, 2), index, phase[:, None, None] * model.c)
    h = h.reshape(6 * n, 6 * n)
    np.testing.assert_allclose(h, h.T.conj(), rtol=0, atol=1e-10)
    wave = np.exp(-2j * np.pi * (cells @ (BASIS @ q))) / np.sqrt(n)
    return h, np.kron(wave, np.eye(6))


def solve(h, projector, phase, labels):
    """Solve K u = lambda M u directly. The displacement columns have unit M-norm."""
    mass = np.repeat(np.where(labels.ravel() == 1, 1, 1 / RATIO), 3)
    squared, u = eigh(h, np.diag(mass), driver="gvd")
    if squared[0] <= 0 or np.min(np.diff(np.sqrt(squared))) < 1e-6:
        raise ValueError("the line-by-line comparison requires positive, isolated modes")
    projected = (projector @ u).T
    w = projected[:, :3] + np.exp(1j * phase) * projected[:, 3:]
    tensor = w[:, :, None] * w[:, None, :].conj()
    return squared, projected, tensor.real, 2 * tensor[:, 0, 2].imag


def one_line(parent, phase, squared, weights, eta, real, calibration):
    band = (32.85, 32.88)
    keep = (squared < band[0] ** 2) | (squared > band[1] ** 2)
    np.testing.assert_array_equal(np.flatnonzero(~keep), [151])
    args = (parent, RATIO, phase, squared[keep], weights[keep])
    naive = recover(*args)
    bounds = missing_band(*args, band, 0.5)
    # Each missing channel attains its minimum second moment at a single frequency.
    np.testing.assert_allclose(bounds, eta, atol=1e-10, rtol=0)
    trace = np.trace(real, axis1=1, axis2=2)
    fraction = trace[151] / trace.sum()
    assert naive < 0 and fraction < 0.0004
    print(
        f"Line 152 at {np.sqrt(squared[151]):.9f} THz omitted, true={eta:+.10f}, "
        f"omitted trace={100 * fraction:.6f}%, naive={naive:+.10f}, "
        f"bounds=[{bounds[0]:+.12f}, {bounds[1]:+.12f}]"
    )

    # Without the bulk fraction, use the additional assumption of just one missing line.
    x = 1 / squared[keep]
    signed = weights[keep, 0] - weights[keep, 1]
    d0, d1, d2 = signed.sum(), signed @ x, signed @ (x * x)
    assert abs(d0) > 1e-4
    corrected = (d2 - d1**2 / d0) / calibration
    np.testing.assert_allclose(corrected, eta, atol=1e-10, rtol=0)
    print(f"One omitted frequency, unknown composition, order={corrected:+.12f}")

    # With the bulk fraction, supply neither the frequency range nor the number missing.
    error = 0.0
    for j in range(len(squared)):
        observed = np.arange(len(squared)) != j
        interval = missing_band(
            parent, RATIO, phase, squared[observed], weights[observed], None, 0.5
        )
        error = max(error, abs(np.array(interval) - eta).max())
    print(f"All {len(squared)} single omissions, maximum endpoint error={error:.3g}")
    assert error < 1e-8


def compare(model, q, *, omission=False):
    rng = np.random.default_rng(617)
    n = np.prod(SHAPE)
    cells = np.indices(SHAPE).reshape(3, n).T
    inverse = np.ravel_multi_index((-cells % SHAPE).T, SHAPE)
    phase = -2 * np.pi * q.sum() / 4
    parent, identity = assemble(model, (1, 1, 1), q)
    lam, _, _, circ = solve(parent, identity, phase, np.array([1, -1]))
    calibration = circ @ lam**-2
    h, p = assemble(model, SHAPE, q)
    errors = []
    for i in range(32):
        counts = (23, 22) if i == 0 else rng.integers(0, n + 1, 2)
        labels = np.array(
            [rng.permutation(np.where(np.arange(n) < c, 1, -1)) for c in counts]
        ).T
        eta = (counts[0] - counts[1]) / n
        y, u, real, signed = solve(h, p, phase, labels)
        twin, _, other, opposite = solve(h, p, phase, labels[inverse, ::-1])
        weights = abs(u @ projection(phase).T) ** 2
        np.testing.assert_allclose(weights[:, 0] - weights[:, 1], signed, atol=1e-13, rtol=0)
        errors.append(
            [
                abs(signed @ y**-2 / calibration - eta),
                abs(recover(parent, RATIO, phase, y, weights) - eta),
                abs(np.sqrt(y) - np.sqrt(twin)).max(),
                abs(real - other).max(),
                abs(signed + opposite).max(),
            ]
        )
        if i == 0 and omission:
            # Exchanging labels without reflecting R is not inversion on this repeat.
            swapped, _, _, _ = solve(h, p, phase, labels[:, ::-1])
            change = abs(np.sqrt(y) - np.sqrt(swapped)).max()
            assert change > 0.05
            print(f"Site swap alone changes frequencies by up to {change:.8f} THz")
            one_line(parent, phase, y, weights, eta, real, calibration)
    peak = np.max(errors, axis=0)
    print(f"q={q}, calibration={calibration:.10g} THz^-4")
    print("Max errors (order, API order, THz, real tensor, circular)", peak)
    np.testing.assert_array_less(peak, 1e-9)


if __name__ == "__main__":
    gp8 = field("gp8")
    compare(gp8, Q_STAR, omission=True)
    compare(gp8, np.array([0.2133, 0.14577, 0.34908]))
