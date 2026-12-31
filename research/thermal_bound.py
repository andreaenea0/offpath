"""Exact trigonometric certificates and a conditional quantum carbon bound.

Run without arguments for the two exact scalar proofs. Add --carbon for the
fixed-centre and harmonically pinned covariance bounds, and the independent
fixed-centre carbon forward calculation.
"""

import argparse
from itertools import product
from math import comb, factorial, prod

import numpy as np

from offpath.thermal import DIAGONALS, EIGHT, SCALE, SEVEN

DEGREE = 60
SUBDIVISIONS = 64
ERROR = 1e-5
RULES = (SEVEN, EIGHT)
PIN_THZ = 8  # Collective pinning frequency in the equal-light-mass comparison.


def positive_on_segment(poly, cell):
    """Sign certificate in a projective chart covering one subinterval.

    Substitute t=(cell+(cell+1)*z)/(SUBDIVISIONS*(1+z)), z>=0.
    Horner iteration keeps the denominator as an exact polynomial.
    """
    top = [poly[-1]]
    for degree, coefficient in enumerate(reversed(poly[:-1]), 1):
        c = coefficient * SUBDIVISIONS**degree
        top = [
            cell * a + (cell + 1) * b + c * comb(degree, k)
            for k, (a, b) in enumerate(zip([*top, 0], [0, *top], strict=True))
        ]
    if min(top) < 0:
        raise ArithmeticError(f"negative coefficient on subinterval {cell}")
    return len(top)


def prove(rule):
    """Four sign choices handle both labels and both displacement signs."""
    # The tetrahedron has zero vector sum and identical phases at the B site.
    assert not np.any(np.sum(DIAGONALS, axis=0))
    assert all(sum(e) % 4 == 3 for e in DIAGONALS)
    assert rule.power in (8, 10) and rule.constant >= 0 and rule.tail >= 0
    assert all(n % 4 in (0, 1, 3) and 1 <= n <= 8 for n in rule.orders)
    pairs = list(zip(rule.orders, rule.weights, strict=True))
    # For |t|>=2, the growth of the linear bound is at most that of B|t|^p.
    assert (
        SCALE + 2 * sum(map(abs, rule.weights)) + 2 * abs(rule.linear)
        < rule.tail * 2**rule.power
    )
    fact = factorial(DEGREE)
    count = 0
    for s, orientation in product((-1, 1), repeat=2):
        poly = [0] * (DEGREE + 1)
        poly[0] = fact * (rule.constant + s * SCALE)
        poly[1] = -fact * orientation * rule.linear
        poly[rule.power] = fact * rule.tail
        for n, a in pairs:
            # Even orders use sin only. Odd orders use s*cos and signed sin.
            sine = -1 if n % 4 == 3 else 1
            for k in range(DEGREE + 1):
                component = orientation * sine if k % 2 else s * (n % 2)
                poly[k] -= component * a * (-1) ** (k // 2) * n**k * (fact // factorial(k))
        # Reserve one integer unit in the numerator for the Taylor remainder.
        assert sum(2 * abs(a) * (2 * n) ** (DEGREE + 1) for n, a in pairs) < factorial(
            DEGREE + 1
        )
        poly[0] -= fact
        count += sum(positive_on_segment(poly, i) for i in range(2 * SUBDIVISIONS))
    print(f"Through {rule.orders[-1]}: {count:,} integer signs, noise factor {rule.noise:.8f}")


def check_margins():
    """Compare exact bounds in inverse-mass units with the test contrast."""
    from fractions import Fraction

    gain = Fraction(100335483507, 2500335483507)
    assert ERROR == 1e-5
    for rule in RULES:
        # Rational upper bound on sqrt(2). Error = 1/100000 per coefficient.
        assert 1414214**2 > 2 * 10**12
        cost = sum(
            abs(w) * (1414214 if n % 2 else 10**6)
            for n, w in zip(rule.orders, rule.weights, strict=True)
        )
        moment = prod(range(1, rule.power, 2)) * Fraction(1, 25) ** (rule.power // 2)
        radius = (rule.constant + rule.tail * moment + Fraction(cost, 10**11)) / SCALE
        assert radius < (Fraction(132737, 10**9) if rule == SEVEN else Fraction(57947, 10**9))
        # For N=432 and N=1024, separately test the larger error budgets.
        nsites, limit = (432, 332) if rule == SEVEN else (1024, 183)
        radius_at_limit = (
            rule.constant + rule.tail * moment + Fraction(cost * limit, 10**13)
        ) / SCALE
        assert radius < radius_at_limit
        assert 2 * radius_at_limit < 4 * gain / nsites
        print(
            f"Raw moment cap {float(moment):.9g}, contrast radius < {float(radius) + 1e-12:.10g}"
        )


def parent_envelope(model, n, a):
    """Enclose all equal-composition isotope patterns without enumerating them.

    Round the archived blocks to the repository convention, then interpret
    the decimal coefficients as exact. Calculations use ball arithmetic.
    """
    from flint import acb, acb_mat, arb

    # Decimal grid and the isotropic sum rule, with an exact factor of three.
    blocks = np.rint(model.c * 10**8).astype(np.int64)
    assert np.max(abs(blocks / 10**8 - model.c)) < 1e-12
    assert np.array_equal(model.r, np.rint(model.r))
    assert int(np.max(abs(blocks))) * len(blocks) * 100 < 2**63
    sites = {tuple(r): c for r, c in zip(model.r, blocks, strict=True)}
    assert len(sites) == len(blocks)
    for r, c in sites.items():
        assert np.array_equal(c, sites[tuple(-x for x in r)].T)
    total = blocks.sum(axis=0)
    shift = np.trace(total[:3, :3] + total[:3, 3:])
    identity = acb_mat(np.eye(6, dtype=int).tolist())
    projector = acb_mat(np.kron([[1, 1], [1, 1]], np.eye(3, dtype=int)).tolist()) / 2
    internal = identity - projector
    roots = [(acb(2 * k) / n).exp_pi_i() for k in range(n)]
    # Upper bound on the covariance at T=1200 K for a 95% curvature floor.
    # The mass unit is rounded down in kg. k_B and h are exact in SI units.
    m = 12 * arb("1.66053e-27")
    kT = arb("1.380649e-23") * 1200
    hbar = arb("6.62607015e-34") / (2 * arb.pi())
    classical = arb(10) ** 20 * kT / (arb("0.95") * m * (2 * arb.pi() * 10**12) ** 2)
    quantum = arb(10) ** 20 * hbar**2 / (12 * m * kT)
    # The full Cartesian model confines all three translations by a common
    # potential. Its stiffness on this space is m_light * omega_pin**2,
    # without the 0.95 factor used on the internal modes.
    omega_pin = 2 * arb.pi() * PIN_THZ * 10**12
    translation = arb(10) ** 20 * kT / (m * omega_pin**2) + quantum
    average = acb_mat(6, 6)
    max_trace = arb(0)
    for k in product(range(n), repeat=3):
        slots = np.zeros((n, 6, 6), dtype=np.int64)
        np.add.at(slots, model.r @ k % n, blocks * 3)
        slots[0] -= np.eye(6, dtype=np.int64) * shift
        d = acb_mat(6, 6)
        for root, slot in zip(roots, slots, strict=True):
            d += acb_mat(slot.tolist()) * root
        d = d / (3 * 10**8)
        gamma = not any(k)
        if gamma:
            d = internal * d * internal + projector
        # The exact matrix is Hermitian by block pairing. Check Sylvester's criterion.
        for size in range(1, 7):
            minor = acb_mat([[d[i, j] for j in range(size)] for i in range(size)])
            if not minor.det().real > 0:
                raise ArithmeticError(f"unresolved positivity at {k}")
        block = d.inv() * classical + identity * quantum
        if gamma:
            block = internal * block * internal
            # Independently reinsert the translation stiffness into the
            # Gamma matrix. The closed form uses a rank-three projector
            # with diagonal blocks I/2, averaged over n**3 wavevectors.
            pinned = d + projector * (arb(PIN_THZ**2) / arb("0.95") - 1)
            direct = pinned.inv() * classical + identity * quantum
            residual = direct - (block + projector * translation)
            assert all(
                abs(residual[i, j]) < arb("1e-20") for i, j in product(range(6), repeat=2)
            )
        average += block
        trace = sum(block[i, i].real for i in range(6))
        max_trace = max_trace.max(trace)
    average = average / n**3
    scale = 2 * arb.pi() / arb(str(a))
    vmax = arb(0)
    for s, e in product((0, 3), DIAGONALS):
        val = sum(
            e[i] * e[j] * average[i + s, j + s].real for i, j in product(range(3), repeat=2)
        )
        vmax = vmax.max(scale**2 * val)
    gain = (arb("13.00335483507") - 12) / (arb("13.00335483507") + 12)
    com = scale * gain * (3 * max_trace / (2 * n**3)).sqrt()
    bound = (vmax.sqrt() + com) ** 2
    if not bound < arb("0.039"):
        raise ArithmeticError("phase variance envelope failed")
    # M >= m_light I is applied before splitting the comparison into
    # internal and translation spaces. No such split of the isotope
    # dynamics, or constraint on the mass centre, is required.
    pinned_bound = vmax + 3 * scale**2 * translation / (2 * n**3)
    if not pinned_bound < arb("0.039"):
        raise ArithmeticError("pinned phase variance envelope failed")
    for label, upper in (("fixed centre", bound), ("collective pinning", pinned_bound)):
        print(f"Uniform phase variance ({label}) < {float(upper.upper()) + 1e-9:.9f} rad^2")


def carbon():
    from flint import ctx
    from recoil_carbon import GAIN, LATTICE, characteristic, covariance, field, modes
    from recoil_geometry import ENERGY, A, geometry
    from two_orders import NEW

    for order in (7, 8):
        g = np.sqrt(3) * 2 * np.pi * order / A
        threshold = g * 1.973269804 / 2
        if order == 7:
            assert threshold < ENERGY and geometry(g, 0.65)[0] > 0.18
        else:
            assert threshold > ENERGY
        print(f"Order {order} open Bragg range above {threshold:.6f} keV")

    for name, a in {**NEW, **LATTICE}.items():
        n = 6 if name in NEW else 8
        print(name)
        with ctx.workprec(128):
            parent_envelope(field(name), n, a)
        omega, v, mass = modes(name, n)
        for temp in (300, 1200):
            cov = covariance(omega, v, mass, temp)
            phase = 2 * np.pi / a * np.asarray(DIAGONALS)
            variances = np.einsum("di,nij,dj->nd", phase, cov, phase)
            assert variances.max() < 0.039
            for rule in RULES:
                g = rule.transfers
                f = characteristic(g.reshape(-1, 3), cov, mass, a).reshape(g.shape[:2])
                lo, hi = (
                    np.asarray(rule.interval(f, moment=rule.moment_cap(0.04), error=ERROR))
                    / GAIN
                )
                assert 0 < lo <= 2 / n**3 <= hi
                if rule == EIGHT or n == 6:
                    counts = rule.counts(
                        f, moment=rule.moment_cap(0.04), error=ERROR, sites=2 * n**3, gain=GAIN
                    )
                    assert counts == (n**3 // 2 + 1, n**3 // 2 - 1)
                print(f"{temp} K through {rule.orders[-1]}: [{lo:.8f}, {hi:.8f}]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--carbon", action="store_true", help="also run carbon calculations")
    arguments = parser.parse_args()
    for r in RULES:
        prove(r)
    check_margins()
    if arguments.carbon:
        carbon()
