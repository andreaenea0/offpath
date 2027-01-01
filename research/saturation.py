"""Can independent Lorentzian saturation produce the archived 50% first harmonic?

The extremum calculation covers all nonnegative microwave powers and widths.
It uses floating spin matrices at discrete tensors and fields. See docs/saturation.md.
"""

from itertools import product
from math import sqrt

import numpy as np
from joint_harmonics import RADII
from nv_parity import D_MHZ, GAMMA_C, GAMMA_E, TENSORS, carrier, tensor_transitions
from odmr import A, read

MIN_STRENGTH = 0.97
FIELDS = [(2, 0.472), (3, 0.4721), (3, 0.473)]


def sector_law(probabilities):
    """Distribution of K from three independent, possibly unequal occupancies."""
    p = np.asarray(probabilities)
    if p.shape != (3,) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("three probabilities required")
    weights = np.ones(1)
    for x in p:
        weights = np.convolve(weights, [1 - x, x])
    return weights


# The four distinct corners up to permutation, plus the 50% reference.
LAWS = np.stack(
    [sector_law([0.5] * 3)] + [sector_law([0.4] * i + [0.6] * (3 - i)) for i in range(4)]
)


def strength_floor(tensor, field):
    """Lower bound on the unnormalized S_+/sqrt(2) strength into the top band."""
    xx, yy, zz, xz = np.abs(tensor)
    perturbation = 1.5 * (xx + yy + zz + 2 * xz + GAMMA_C * field)
    gap0, gap1 = GAMMA_E * field - D_MHZ, carrier(field)
    if not (perturbation < 900 and gap0 > 10350 and gap1 > 16090):
        raise ValueError("outside the high-field perturbation bound")
    a, b = perturbation / (gap0 - perturbation), perturbation / (gap1 - perturbation)
    return (sqrt((1 - a * a) * (1 - b * b)) - a * b) ** 2


def sticks(tensor, field):
    """Conditional squared strengths, first phasors and initial-state probabilities."""
    assert strength_floor(tensor, field) > MIN_STRENGTH
    rows = []
    for k in range(4):
        f, w = tensor_transitions(k, tensor, field)
        unit = np.exp(2j * np.pi * (f - carrier(field)) / A)
        rows.append((w.ravel(), unit.ravel(), np.repeat([k], w.size)))
    weight, phase, sector = map(np.concatenate, zip(*rows, strict=True))
    keep = weight > 0
    return weight[keep], phase[keep], LAWS[:, sector[keep]] / 2 ** sector[keep]


def ceiling(weight, phase, probs, n_power=24, n_width=48):
    """Uniform bound using monotone corner enclosures, including the infinite tail.

    The normalized area is m/sqrt(1-u+u*m), u = s/(1+s).
    A Lorentzian multiplies the first Fourier coefficient by
    exp(-x*sqrt(1-u+u*m)). We allow m in [MIN_STRENGTH*w,w] separately per line.
    """
    u = 1 - np.linspace(1, 0, n_power + 1)[:, None] ** 4
    x = np.expm1(np.linspace(0, np.log(21), n_width + 1))[:, None, None]
    scale = np.sqrt((1 - u) + u * weight)
    area = weight / scale
    rho = MIN_STRENGTH
    denominator = (rho * area[:-1]) @ probs.T
    high = area[None, 1:] * np.exp(-x * sqrt(rho) * scale[None, 1:])
    low = np.zeros_like(high)
    low[:-1] = rho * area[None, :-1] * np.exp(-x[1:] * scale[None, :-1])
    # Enclose a box of phasor amplitudes by a disk centred at the midpoint.
    centre = ((high + low) * phase) @ probs.T
    radius = (high - low) @ probs.T
    return ((abs(centre) + radius) / (2 * denominator)).max(axis=(0, 1))


def scan(field):
    """Report one ceiling per tensor family and concentration scenario."""
    for tensor, base in TENSORS.items():
        values = []
        for signs in product([-1, 0, 1], repeat=4):
            components = np.array(base) + np.array(signs) * RADII[tensor]
            values.append(ceiling(*sticks(components, field)))
        yield np.max(values, axis=0)


def held_out_area(powers, area_low, area_high):
    """Sharp interval for full contrast area at the middle of three ordered powers.

    The class is I(P) = P * sum_j a_j/sqrt(1 + b_j*P), with arbitrary fixed
    positive a_j and nonnegative b_j. The lower endpoint can be limiting.
    """
    p = np.asarray(powers, dtype=float)
    if p.shape != (3,) or not np.isfinite(p).all() or p[0] <= 0 or np.any(np.diff(p) <= 0):
        raise ValueError("use three increasing positive powers")
    if min(area_low, area_high) <= 0 or not np.isfinite([area_low, area_high]).all():
        raise ValueError("use positive finite areas")
    a, b, c = p
    t0 = sqrt(a / c)
    mean = (area_high / c) / (area_low / a)
    if mean < t0 - 1e-14 or mean > 1 + 1e-14:
        raise ValueError("endpoint areas violate independent saturation")
    mean = np.clip(mean, t0, 1.0)
    lam = (c - b) / (c - a)
    weight = (mean - t0) / (1 - t0)
    lower = (1 - weight) * sqrt(a / b) + weight
    upper = mean / sqrt(lam * mean**2 + (1 - lam))
    return area_low * b / a * np.array([lower, upper])


def check():
    rows = list(read())
    for fig, field in FIELDS:
        observed = min(np.hypot(*r[4:6]) for r in rows if r[:2] == [fig, 0.5])
        caps = np.array(list(scan(field)))
        assert caps.shape == (4, 5)
        nominal, wide = caps[:, 0].max(), caps[:, 1:].max()
        print(
            f"Fig {fig}, {field} T: measured minimum {observed:.8f}, "
            f"50% ceiling {nominal:.8f}, 40–60% ceiling {wide:.8f}"
        )
        print("  family ceilings", caps.max(axis=1))
        print("  minimum loss if sole extra effect", (observed - wide) / (1 + observed))
        assert nominal < 0.106 and wide < 0.126 and observed > 0.224
        assert (observed - wide) / (1 + observed) > 0.08
    print("Three-power example at P=4:", held_out_area((1, 4, 9), 1, 4.5))


if __name__ == "__main__":
    check()
