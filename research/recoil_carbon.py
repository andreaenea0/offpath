"""Fixed 1,024-site test. Generate ionic characteristic functions from thermal motion.

Only the forward simulation sees the mass map, modes and local covariances.
The inversion receives Fourier coefficients and a bound on basin crossings.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from carbon import HEAVY, field, sum_rule
from one_pair import exchanged
from scipy.constants import atomic_mass, hbar, k
from scipy.special import erfc

from offpath.isotope import periodic
from offpath.recoil import compact, local, outside_budget, stencil

LATTICE = {"gp8": 3.576324, "mp-66": 3.55668874}
RATIO = 12 / HEAVY
GAIN = (1 - RATIO) / (1 + RATIO)
ERROR = 1e-6


def modes(case, n):
    """Solve the periodic mass problem at Gamma, retaining all internal modes."""
    model = sum_rule(field(case))[0]
    labels = exchanged(n).reshape(-1)
    masses = np.where(labels > 0, 12, HEAVY)
    scale = np.sqrt(12 / masses).repeat(3)
    force = periodic(model, np.zeros(3), (n,) * 3).real
    d = force * scale[:, None] * scale
    rigid = np.kron(np.sqrt(masses / masses.sum())[:, None], np.eye(3))
    # Restrict to the subspace of fixed centre of mass. Rounding the force
    # constants before the isotropic sum rule leaves a tiny shear residual.
    dr = d @ rigid
    print(f"{case} translation residual norm {np.linalg.norm(dr, 2):.5g} THz^2")
    if np.linalg.norm(dr, 2) > 1e-6:
        raise ArithmeticError("translation residual exceeds the parent sum-rule tolerance")
    d -= dr @ rigid.T + rigid @ (dr.T - (rigid.T @ dr) @ rigid.T)
    lam, v = np.linalg.eigh(d)
    if abs(lam[:3]).max() > 1e-8 or lam[3] < 1e-8:
        raise ArithmeticError("inconclusive: expected exactly three zero modes")
    np.testing.assert_allclose(
        rigid.T @ v[:, :3] @ v[:, :3].T @ rigid, np.eye(3), rtol=0, atol=1e-10
    )
    return 2 * np.pi * 1e12 * np.sqrt(lam[3:]), v[:, 3:].reshape(-1, 3, len(lam) - 3), masses


def covariance(omega, vectors, masses, temp):
    """Diagonal site blocks in square angstroms. The centre of mass is fixed."""
    if temp < 0:
        raise ValueError("negative temperature")
    thermal = 1 if temp == 0 else 1 / np.tanh(hbar * omega / (2 * k * temp))
    scale = hbar * thermal / (2 * atomic_mass * omega) * 1e20
    cov = np.einsum("iak,ibk,k->iab", vectors, vectors, scale) / masses[:, None, None]
    assert np.linalg.eigvalsh(cov).min() > 0
    np.testing.assert_allclose(
        np.trace(cov, axis1=1, axis2=2) @ masses, scale.sum(), rtol=1e-11
    )
    return cov


def characteristic(g, cov, masses, a):
    """One Fourier coefficient per integer transfer, without cubic averaging."""
    q = 2 * np.pi / a * g
    debye = np.exp(-0.5 * (q[:, None, :] * (q @ cov).transpose(1, 0, 2)).sum(-1))
    w = 1 / masses
    w = w / w.sum()
    z = (1j) ** (g.sum(axis=1) % 4)
    return debye[:, ::2] @ w[::2] + z * (debye[:, 1::2] @ w[1::2])


def crossing(cov, a):
    """Twice a worst-site union bound, without assuming independent components."""
    var = np.diagonal(cov, axis1=1, axis2=2)
    return 2 * erfc(a / (8 * np.sqrt(2 * var))).sum(axis=1).max()


def evaluate(case, n, temp, masses, cov, records):

    a = LATTICE[case]
    eta = 2 / n**3
    tail = crossing(cov, a)
    passed = []
    print(
        f"{case}  {len(masses)} atoms, {temp} K, U={np.trace(cov.mean(0)) / 3:.9g}, tail={tail:.3g}"
    )
    for degree, rule in (
        ("2", stencil(2)),
        ("3", stencil(3)),
        ("compact", compact()),
        ("local", local()),
    ):
        allowance = outside_budget(rule, tail / 2) if degree == "local" else tail
        data = characteristic(rule.g, cov, masses, a)
        twin = (1j) ** (rule.g.sum(axis=1) % 4) * data.conj()

        def bounds(f, rule=rule, allowance=allowance):
            return np.array(rule.interval(f, error=ERROR, leakage=allowance)) / GAIN

        lo, hi = bounds(data)
        np.testing.assert_allclose(bounds(twin), [-hi, -lo], atol=1e-10, rtol=0)
        left, right = bounds((data + twin) * 0.5)
        assert left <= 0 <= right and lo <= eta <= hi
        must_resolve = temp == 300 and degree == "3"
        ok = lo > 0.001 if must_resolve else lo <= 0 <= hi
        status = "post hoc" if degree in ("compact", "local") else "smoke only"
        if n == 8 and degree in ("2", "3"):
            passed.append(bool(ok))
            status = f"frozen test={ok}"
        records.append(
            {
                "model": case,
                "temperature_K": temp,
                "rule": degree,
                "U_A2": np.trace(cov.mean(0)) / 3,
                "tail": allowance,
                "center": (lo + hi) / 2,
                "witness": np.dot(rule.v, data).real,
                "cost": rule.cost,
                "lower": lo,
                "upper": hi,
            }
        )
        print(
            f"d={degree}  [{lo:+.10f}, {hi:+.10f}]  "
            f"V={np.dot(rule.v, data).real:.9g}  noise={rule.cost * ERROR:.9g}  "
            f"{status}"
        )
    return all(passed)


def check_records(records):
    """Check all plotted values and the labels from the repository copy."""
    path = Path(__file__).resolve().parents[1] / "data/carbon/recoil.csv"
    with path.open(newline="") as src:
        for record, saved in zip(records, csv.DictReader(src), strict=True):
            if record.keys() != saved.keys():
                raise AssertionError("unexpected CSV columns")
            for key, value in record.items():
                if key in ("model", "temperature_K", "rule"):
                    if str(value) != saved[key]:
                        raise AssertionError(f"mismatched {key}")
                else:
                    np.testing.assert_allclose(
                        value, float(saved[key]), atol=1e-10, rtol=1e-9, err_msg=key
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="run the frozen 1,024-site test")
    parser.add_argument("--csv", type=Path, help="write numerical records for plotting")
    args = parser.parse_args()
    records = []
    size = 8 if args.full else 4
    decisions = []
    for name in LATTICE:
        freq, u, mass = modes(name, size)
        for temperature in (300, 1200):
            blocks = covariance(freq, u, mass, temperature)
            decisions.append(evaluate(name, size, temperature, mass, blocks, records))
    if args.full and not all(decisions):
        raise SystemExit("at least one frozen prediction missed")
    if args.full and not args.csv:
        check_records(records)
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
