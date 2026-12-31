"""Unfolded polarization moments for periodic isotope textures.

Each chemical cell contains sites A and B. K is the parent force matrix
divided by the light mass. q, R use primitive fractions and cell indices.
The first block of a folded star is always the observed wavevector.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Spectrum:
    squared: np.ndarray
    weight: np.ndarray
    angular: np.ndarray
    canonical: np.ndarray
    displacement: np.ndarray

    def moments(self):
        """First moments in squared frequency, ordered as the three vector channels."""
        return self.squared @ np.stack((self.angular, self.canonical, self.displacement))

    def broaden(self, frequencies, sigma, *, channel="angular"):
        """Peak-normalised Gaussian sum. This is a resolution test, not a lifetime."""
        f = np.asarray(frequencies, float)
        if (
            f.ndim != 1
            or not np.isfinite(f).all()
            or not np.isfinite(sigma)
            or sigma <= 0
            or channel not in ("angular", "canonical", "displacement")
        ):
            raise ValueError("use finite frequencies, a positive width and a vector channel")
        if np.min(self.squared) < 0:
            raise ValueError("real frequencies required for broadening")
        g = (f[:, None] - np.sqrt(self.squared)) / sigma
        return np.exp(-0.5 * g * g) @ getattr(self, channel)


def _texture(spins):
    a = np.asarray(spins)
    if (
        a.ndim != 2
        or a.shape[1] != 2
        or not a.shape[0]
        or np.iscomplexobj(a)
        or not np.isin(a, [-1, 1]).all()
    ):
        raise ValueError("expected one pair of +1 (light), -1 (heavy) labels per cell")
    return a.astype(float)


def order(spins):
    """Difference between the two light-isotope site fractions."""
    a, b = _texture(spins).mean(axis=0)
    return float((a - b) / 2)


def _scales(ratio):
    if not np.isfinite(ratio) or not 0 < ratio < 1:
        raise ValueError("expected a light to heavy mass ratio strictly between zero and one")
    return np.sqrt(ratio), ratio


def fold(blocks, characters):
    """Return a twisted cell-space K from a full star and its character table.

    characters[r,g] = exp(2 pi i g.r), with g=0 first and no normalisation.
    The twist by the observed q has already been absorbed into the basis.
    """
    h = np.asarray(blocks, complex)
    u = np.asarray(characters, complex)
    if (
        h.ndim != 3
        or h.shape[1:] != (6, 6)
        or not len(h)
        or u.shape != (len(h), len(h))
        or not np.isfinite(h).all()
        or not np.isfinite(u).all()
        or not np.allclose(h, h.conj().swapaxes(1, 2), atol=1e-9, rtol=0)
        or not np.allclose(u[:, 0], 1, atol=1e-12, rtol=0)
        or not np.allclose(u.conj().T @ u / len(h), np.eye(len(h)), atol=1e-11, rtol=0)
    ):
        raise ValueError("expected Hermitian 6x6 blocks and an orthogonal character table")
    k = np.einsum("ig,gab,jg->iajb", u, h, u.conj(), optimize=True) / len(h)
    return k.reshape(6 * len(h), -1)


def periodic(model, q, shape):
    """Build the cell kernel directly from real translations, independently of fold."""
    shape = np.asarray(shape)
    q = np.asarray(q, float)
    if (
        model.ndim != 3
        or model.size != 6
        or shape.shape != (3,)
        or shape.dtype.kind not in "iu"
        or not (shape > 0).all()
        or q.shape != (3,)
        or not np.isfinite(q).all()
    ):
        raise ValueError("use a 3D two-site model, finite q and three positive cell counts")
    x = np.indices(shape).reshape(3, -1).T
    size = len(x)
    terms = model.c * np.exp(2j * np.pi * (model.r @ q))[:, None, None]
    table = np.zeros((size, 6, 6), complex)
    np.add.at(table, np.ravel_multi_index((model.r % shape).T, shape), terms)
    # Block (i,j) sums all translations R taking i into image class j.
    offsets = (x[None, :, :] - x[:, None, :]) % shape
    indices = np.ravel_multi_index(offsets.transpose(2, 0, 1), shape)
    return table[indices].transpose(0, 2, 1, 3).reshape(6 * size, 6 * size)


def _cross(a, b):
    return np.cross(a.conj(), b).imag.sum(axis=1)


def unfold(kernel, spins, ratio):
    """Dense reference eigensolve. Each projection keeps its unfolded spectral weight."""
    a = _texture(spins)
    k = np.asarray(kernel, complex)
    n = len(a)
    if (
        k.shape != (6 * n, 6 * n)
        or not np.isfinite(k).all()
        or not np.allclose(k, k.conj().T, atol=1e-9, rtol=0)
    ):
        raise ValueError("cell-space force matrix and texture disagree")
    beta, _ = _scales(ratio)
    scale = np.repeat(np.where(a.ravel() == 1, 1.0, beta), 3)
    lam, v = np.linalg.eigh(scale[:, None] * k * scale)

    def project(x):
        return x.reshape(n, 6, -1).sum(axis=0).T.reshape(-1, 2, 3) / np.sqrt(n)

    e = project(v)
    u = project(v * scale[:, None])
    p = project(v / scale[:, None])
    return Spectrum(
        lam, (abs(e) ** 2).sum(axis=(1, 2)), _cross(e, e), _cross(u, p), _cross(u, u)
    )


def axial(block):
    """Imaginary axial contraction of a 3x3 matrix, with no factor of one half."""
    a = np.asarray(block)
    if a.shape[-2:] != (3, 3):
        raise ValueError("expected Cartesian blocks")
    return (a[..., [2, 0, 1], [1, 2, 0]] - a[..., [1, 2, 0], [2, 0, 1]]).imag


def bond_weights(model, q):
    """Coefficients of the same-site pair correlations in the three axial components."""
    q = np.asarray(q, float)
    if (
        model.ndim != 3
        or model.size != 6
        or q.shape != (3,)
        or not np.isfinite(q).all()
        or not np.array_equal(model.c[:, :3, :3], model.c[:, 3:, 3:].transpose(0, 2, 1))
    ):
        raise ValueError("expected inversion-related same-site blocks at finite q")
    return axial(model.c[:, :3, :3] * np.exp(2j * np.pi * (model.r @ q))[:, None, None])


def moments_from_pairs(model, q, texture, ratio):
    """O(N log N) periodic pair formula. The texture must have shape (nx,ny,nz,2)."""
    t = np.asarray(texture)
    if t.ndim != 4 or t.shape[-1] != 2:
        raise ValueError("expected three cell axes and two sites")
    a = _texture(t.reshape(-1, 2))
    eta = order(a)
    k = bond_weights(model, q)
    g = k.sum(axis=0)
    axes = (0, 1, 2)
    power = abs(np.fft.fftn(a.reshape(t.shape), axes=axes)) ** 2
    diff = np.fft.ifftn(power[..., 0] - power[..., 1], axes=axes).real / len(a)
    corr = diff[tuple((model.r % t.shape[:3]).T)] @ k
    beta, rho = _scales(ratio)

    def moment(b):
        return (1 - b * b) * eta * g + ((1 - b) / 2) ** 2 * corr

    return np.array([moment(beta), (1 - rho) * eta * g, moment(rho)])
