"""Post hoc tensor stress test of the two Fourier coefficients at nominal 50%."""

from itertools import product
from math import comb

import numpy as np
from nv_parity import TENSORS, carrier, lines, tensor_transitions
from odmr import A, read

# Table I in Rao & Suter, PRB 94, 060101(R), in MHz. No covariance assumed.
RADII = {
    1: (1.1, 1, 4.3, 1.2),
    2: (1.1, 1, 4.3, 1.2),
    3: (2.4, 1, 3.3, 2.8),
    4: (2.4, 1, 3.3, 2.8),
}


def limits(components, field):
    """Bound |P1| and |P3-3P1| before common convolution for arbitrary spin mixtures."""
    vertices = np.zeros((1, 2), complex)
    for k in range(4):
        f, w = tensor_transitions(k, components, field)
        unit = np.exp(2j * np.pi * (f - carrier(field)) / A)
        candidates = np.stack([(w * unit**m).sum(axis=0) for m in (1, 3)], axis=1)
        vertices = (vertices[:, None, :] + (comb(3, k) / 8) * candidates).reshape(-1, 2)
    assert vertices.shape == (64, 2)
    p, q = vertices.T
    return np.max(abs(p)), np.max(abs(q - 3 * p))


def grid(field):
    """Discrete sensitivity scenarios. Intermediate tensors need separate analysis."""
    for tensor, base in TENSORS.items():
        for signs in product([-1, 0, 1], repeat=4):
            components = np.array(base) + np.array(signs) * RADII[tensor]
            yield limits(components, field)


def third_floor(first, caps, multiple=3):
    """Smallest necessary third harmonic over a union of spin models."""
    maxima, errors = np.asarray(caps).T
    possible = maxima >= first
    if not np.any(possible):
        return np.inf
    z = first / maxima[possible]
    transfer = np.maximum(0.0, 4 * z**3 - 3 * z)
    return np.min(np.maximum(0.0, multiple * first - errors[possible]) * transfer)


def minimum_loss(first, third, caps):
    """Necessary missing mass if the sole additional effect is arbitrary cropping."""
    lo, hi = 0.0, first / (1 + first)
    for _ in range(55):
        drop = (lo + hi) / 2
        floor = third_floor(max(0.0, first * (1 - drop) - drop), caps)
        if floor > third * (1 - drop) + drop:
            lo = drop
        else:
            hi = drop
    return lo


def observations(rows, fig):
    traces = np.array([r[4:8] for r in rows if r[:2] == [fig, 0.5]])
    return min(np.hypot(*traces[:, :2].T)), max(np.hypot(*traces[:, 2:].T))


def sector_response(field):
    """Equal initial populations within each K, tensor assignment 1."""
    values = []
    for k in range(4):
        f, w = np.array(lines(k, 1, field)).T
        z = np.exp(2j * np.pi * (f - carrier(field)) / A)
        values.append([w @ z, w @ (z**3)])
    return np.array(values)


def gain_floor(first, field, ratio):
    """K-dependent sampling ratios bounded by ratio. Check all box vertices."""
    gains = np.array(list(product([1, ratio], repeat=4))) * [1, 3, 3, 1]
    weights = gains / gains.sum(axis=1, keepdims=True)
    p, q = (weights @ sector_response(field)).T
    return third_floor(first, [(max(abs(p)), max(abs(q - p)))], multiple=1)


def construct(row, field):
    """A positive five-Gaussian kernel matching both complex harmonics at gain 1.70.

    These MHz shifts act on f - carrier(field), producing offsets about the
    plotted reference. To use absolute lines, add reference - carrier(field)
    to the shifts. Fig. 3 only supplies offsets about its plotted zero.
    """
    even = 1.70
    areas = np.array([even, 3, 3 * even, 1])
    pre = areas @ sector_response(field) / areas.sum()
    target = np.array([row[4] + 1j * row[5], row[6] + 1j * row[7]])
    phase = np.angle(target[0] / pre[0])
    centres = A * phase / (2 * np.pi) + np.array([-22, -8, 0, 8, 22])
    omega = 2 * np.pi * np.array([[1], [3]]) / A
    transfer = np.exp(1j * omega * centres - 0.5 * (4 * omega) ** 2)
    system = np.vstack([np.ones(5), transfer.real, transfer.imag])
    rhs = target / pre
    weights = np.linalg.solve(system, np.r_[1, rhs.real, rhs.imag])
    assert np.linalg.cond(system) < 500 and np.all(weights > 0)
    np.testing.assert_allclose(weights.sum(), 1, atol=1e-12, rtol=0)
    np.testing.assert_allclose(pre * (transfer @ weights), target, atol=1e-12, rtol=0)
    return centres, weights


def check():
    rows = list(read())
    for fig, field in ((2, 0.472), (3, 0.4721), (3, 0.473)):
        a, b = observations(rows, fig)
        caps = np.array(list(grid(field)))
        assert caps.shape == (324, 2)
        floor = third_floor(a, caps)
        lost = minimum_loss(a, b, caps)
        print(
            f"Fig {fig}, {field} T: |C1| ≥ {a:.8f}, |C3| ≤ {b:.8f}, "
            f"max allowed |P1| {max(caps[:, 0]):.8f}, viable tensors by |C1| "
            f"{np.sum(caps[:, 0] >= a)}, required |C3| ≥ {floor:.8f}, loss ≥ {lost:.8f}"
        )
        assert max(caps[:, 0]) > a
        assert floor > b and lost > 0
        if fig == 2:
            lower = gain_floor(a, field, 1.665)
            print(f"Gain ratio ≤1.665 requires |C3| ≥ {lower:.8f}")
            assert lower > b
        fits = [construct(r, field) for r in rows if r[:2] == [fig, 0.5]]
        print(f"Gain 1.70: smallest kernel weight {min(min(w) for _, w in fits):.6f}")


if __name__ == "__main__":
    check()
