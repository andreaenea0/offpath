"""Realise the three phase classes at two wavevectors with 18 longitudinal directions.

Each ideal scalar spectrum supplies a quadratic form along Q = q + G.
Six such directions per phase suffice for a real symmetric tensor. This
checks reciprocal geometry only, without modelling probe matrix elements.
"""

from itertools import product

import numpy as np
from flint import fmpz_mat
from isotope_order import TARGET

# Coordinates in 2 pi / a. The B site is displaced by (1,1,1)/4.
CLASSES = ((0, 1), (2, -1), (3, 1j))
GENERIC = np.array([1, 2, 3]) / 7


def _zones(target):
    """Choose the shortest transfers, breaking ties by lexicographic G."""
    for q, denominator in ((np.array([0, 8, 15]), 16), (np.array([1, 2, 3]), 7)):
        if np.array_equal(target, q / denominator):
            break
    else:
        raise ValueError("use (0,8,15)/16 or (1,2,3)/7 in conventional coordinates")
    zone = np.array(
        [g for g in product(range(-4, 5), repeat=3) if len({v % 2 for v in g}) == 1]
    )
    vectors = denominator * zone + q
    phase = np.exp(-0.5j * np.pi * q.sum() / denominator)
    for residue, factor in CLASSES:
        indices = np.flatnonzero(zone.sum(axis=1) % 4 == residue)
        lengths = (vectors[indices] ** 2).sum(axis=1)
        pick = indices[np.argsort(lengths, kind="stable")[:6]]
        v = vectors[pick]
        # Any omitted G outside the box has |q + G| > 4 in at least one coordinate.
        if (v**2).sum(axis=1).max() >= (4 * denominator) ** 2:
            raise ArithmeticError("increase the reciprocal search box")
        z = np.exp(-0.5j * np.pi * v.sum(axis=1) / denominator)
        np.testing.assert_allclose(z, factor * phase, atol=2e-15, rtol=0)
        yield residue, zone[pick], v, denominator


def directions(target=TARGET):
    """Unit vectors of shape (3, 6, 3) in phase order z, -z, iz."""
    v = np.stack([v for _, _, v, _ in _zones(target)])
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _dyads(v):
    x, y, z = np.moveaxis(v, -1, 0)
    return np.stack((x * x, y * y, z * z, y * z, x * z, x * y), axis=-1)


def _design(unit):
    # Orthonormal coordinates for the Frobenius norm on symmetric matrices.
    return _dyads(unit) * np.sqrt([1, 1, 1, 2, 2, 2])


def reconstruct(unit, values):
    """Recover symmetric tensors from six scalar quadratic forms per phase."""
    coeff = np.linalg.solve(_design(unit), values[..., None])[..., 0]
    tensor = coeff[..., [[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    return tensor / np.sqrt(2 - np.eye(3))


def check(target=TARGET):
    unit = directions(target)
    # Test the scalar-to-tensor inversion independently of the phonon solver.
    rng = np.random.default_rng(20261231)
    h = rng.normal(size=(3, 3, 3))
    tensor = h @ h.transpose(0, 2, 1)
    values = np.einsum("pki,pij,pkj->pk", unit, tensor, unit)
    np.testing.assert_allclose(reconstruct(unit, values), tensor, atol=1e-13, rtol=0)
    for (residue, zone, v, denominator), design in zip(
        _zones(target), _design(unit), strict=True
    ):
        # Nonzero row and column scalings preserve rank. Avoid irrational
        # normalisations entirely for this determinant.
        det = fmpz_mat(_dyads(v).tolist()).det()
        if det == 0:
            raise ArithmeticError("the six directions do not span the tensor")
        max_q = np.linalg.norm(v, axis=1).max() / denominator
        print(
            f"q={np.rint(np.asarray(target) * denominator).astype(int).tolist()}/{denominator} "
            f"residue={residue} det={det} cond={np.linalg.cond(design):.6f} "
            f"max |Q|={max_q:.8f} G={zone.tolist()}"
        )


if __name__ == "__main__":
    check()
    check(GENERIC)
