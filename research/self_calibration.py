"""Reconstruct the parent compliance and isotope order at one reduced wavevector.

The inverse takes three real displacement tensors per inverse moment, one
zeroth weight and one signed circular difference. The parent force field
and isotope labels are used only to synthesise and check these observations.
"""

import numpy as np
from carbon import BASIS, CASES, field
from isotope_order import CHAR, FILES, POINTS, RATIO, TARGET, blocks
from scipy.linalg import eigh
from zone_directions import directions, reconstruct

from offpath.circular import projection
from offpath.isotope import fold, order

UNIT = directions()
PHASE = -2 * np.pi * TARGET.sum() / 4
EYE = np.eye(3)
SKEW = np.cross(EYE[None], EYE[:, None])  # generators of real 3x3 skew matrices


def split(tensors, phase):
    """Invert W(z) = 2 R + 2 Re(conj(z) B) at z, -z and i z."""
    w, x, y = tensors
    r = (w + x) / 4
    b = np.exp(1j * phase) * ((w - x) / 4 + 0.5j * (y - 2 * r))
    return r, b


def compliance(r, b, d, f):
    """Use the linear inverse when resolved, otherwise test both axial signs."""
    cols = (SKEW @ b - b @ SKEW).reshape(3, 9)
    target = ((f - r @ b - b @ r) / 1j).ravel()
    matrix = np.hstack((cols.real, cols.imag)).T
    coeff, _, _, singular = np.linalg.lstsq(matrix, np.r_[target.real, target.imag], rcond=None)
    scale = np.linalg.norm(r)
    if singular[-1] > 1e-10 * scale:
        axes = [coeff]
        condition = singular[0] / singular[-1]
    else:
        # In three dimensions C = [c]_x, so C^2 - tr(C^2) I / 2 = c c^T.
        square = r @ r + (b @ b.conj().T).real - d
        outer = square - np.trace(square) * EYE / 2
        eig, vectors = np.linalg.eigh(outer)
        if eig[-1] < 1e-12 * scale**2:
            raise ValueError("unresolved axial magnitude in the singular branch")
        c = vectors[:, -1] * np.sqrt(eig[-1])
        axes = [c, -c]
        condition = np.inf

    valid = []
    for axis in axes:
        a = r + 1j * np.einsum("i,ijk->jk", axis, SKEW)
        h = np.block([[a, b], [b.conj(), a.conj()]])
        aa, ab = np.hsplit((h @ h)[:3], 2)
        residual = np.linalg.norm(aa.real - d) + np.linalg.norm(ab - f)
        if residual < 1e-9 * scale**2 and np.linalg.eigvalsh(h)[0] > 0:
            valid.append(h)
    if len(valid) != 1:
        raise ValueError(f"{len(valid)} admissible parent matrices")
    return valid[0], condition


def recover(zeroth, first, second, difference, phase=PHASE, ratio=RATIO):
    """Return H, bulk light fraction, site imbalance, commutator condition and gain."""
    if not np.isrealobj(first) or not np.isrealobj(second):
        raise ValueError("the calibration uses only real linear-polarisation data")
    fraction = (zeroth / 2 - ratio) / (1 - ratio)
    tau = fraction + (1 - fraction) / ratio
    r, b = split(first, phase)
    d, f = split(second / tau, phase)
    h, condition = compliance(r, b, d, f)
    response = h @ projection(phase)[0].conj()
    gain = (1 / ratio - 1) * (abs(response[3:]) ** 2 - abs(response[:3]) ** 2).sum()
    if abs(gain) <= 1e-12 * np.vdot(response, response).real:
        raise ValueError("unresolved y circular contrast")
    return h, fraction, difference / gain, condition, gain


def observe(kernel, spins, phase=PHASE, unit=UNIT):
    """Generate absolute linear and circular weights by a generalised eigensolve."""
    mass = np.repeat(np.where(spins.ravel() == 1, 1, 1 / RATIO), 3)
    lam, modes = eigh(kernel, np.diag(mass))
    if lam[0] <= 1e-12 * lam[-1]:
        raise ValueError("inverse moments require a positive twisted sector")
    n = len(spins)
    u = modes.reshape(n, 6, -1).sum(axis=0) / np.sqrt(n)
    z = np.exp(1j * phase) * np.array([1, -1, 1j])
    w = u[:3] + z[:, None, None] * u[3:]
    intensities = abs(unit @ w) ** 2
    tensors = [reconstruct(unit, intensities @ lam ** (-p)) for p in (1, 2)]
    circular = abs(projection(phase) @ u) ** 2 @ (lam**-2)
    return intensities[0, 0].sum(), *tensors, circular[0] - circular[1]


def rank_controls():
    """Opposite orders with identical moment data when B is scalar."""
    data = []
    for sign in (-1, 1):
        a = EYE + sign * 0.12j * SKEW[1]
        b = 0.15 * EYE
        h = np.block([[a, b], [b, a.conj()]])
        obs = observe(np.linalg.inv(h), np.array([[sign, -sign]]))
        data.append(np.concatenate([np.ravel(x) for x in obs]))
        try:
            recover(*obs)
        except ValueError as exc:
            if "2 admissible" not in str(exc):
                raise
        else:
            raise AssertionError("scalar coupling should be rejected")
    np.testing.assert_allclose(*data, rtol=0, atol=1e-13)
    assert abs(data[0][-1]) > 1e-3

    # A two-dimensional eigenspace of B leaves one commuting rotation.
    # Rotation about y does not commute, so the two signs are distinguishable.
    a = EYE + 0.12j * SKEW[1]
    b = np.diag([0.15, 0.15, 0.3])
    h = np.block([[a, b], [b, a.conj()]])
    estimated, _, eta, cond, _ = recover(*observe(np.linalg.inv(h), np.array([[1, -1]])))
    assert np.isinf(cond)
    np.testing.assert_allclose(estimated, h, atol=1e-12, rtol=0)
    np.testing.assert_allclose(eta, 1, atol=1e-12, rtol=0)


def check():
    rank_controls()
    for name in (*FILES, *CASES):
        parents = blocks(name) if name in FILES else field(name).matrices(POINTS @ BASIS)
        kernel = fold(parents, CHAR)
        reference = np.linalg.inv(parents[0])
        errors = []
        for code in range(256):
            spins = (1 - 2 * ((code >> np.arange(8)) & 1)).reshape(4, 2)
            h, fraction, eta, condition, gain = recover(*observe(kernel, spins))
            errors.append(
                [
                    np.linalg.norm(h - reference) / np.linalg.norm(reference),
                    abs(fraction - (1 + spins.mean()) / 2),
                    abs(eta - order(spins)),
                ]
            )
        worst = np.max(errors, axis=0)
        if not np.all(worst < 1e-9):
            raise AssertionError(f"{name} reconstruction failed: {worst}")
        # A separate sensitivity calculation at half composition, holding H fixed.
        response = h @ projection(PHASE)[0].conj()
        noise = (1 + 1 / RATIO) * np.vdot(response, response).real / abs(gain)
        print(
            f"{name:6s}  rel(H)={worst[0]:.3g}  |df|={worst[1]:.3g}  "
            f"|deta|={worst[2]:.3g}  cond={condition:.5f}  noise={noise:.3f}"
        )


if __name__ == "__main__":
    check()
