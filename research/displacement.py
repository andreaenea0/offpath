"""Fixed-force predictions against Wilson U_iso from Beyer et al. (2023).

The input columns in data/carbon/wilson.csv come from Tables S1 and S2 of
10.1107/S2053273322010154. All displacements here are in 10^-6 angstrom^2.
See docs/displacement.md for the distinction between experiment and theory.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from carbon import field, sum_rule
from scipy.constants import atomic_mass, hbar, k

from offpath import Model

DATA = Path(__file__).resolve().parents[1] / "data/carbon/wilson.csv"
FIELDS = ("gp", "gp6", "gp8", "gl", "mp-66")
MASS = 12.011  # virtual crystal, atomic mass units
UNIT = 1e26  # square metres to 10^-6 square angstroms


def parent(name):
    """Apply the usual trace shift and cancel the remaining Gamma residual."""
    model, _ = sum_rule(field(name))
    d = model.matrices(np.zeros(3)).real
    internal = np.kron([[0.5, -0.5], [-0.5, 0.5]], np.eye(3))
    residual = d - internal @ d @ internal
    assert np.linalg.norm(residual, 2) < 1e-6
    blocks = model.c.copy()
    blocks[np.all(model.r == 0, axis=1)] -= residual
    fixed = Model(model.r, blocks)
    gamma = fixed.spectrum(np.zeros(3))
    assert np.max(abs(gamma[:3])) < 1e-9 and gamma[3] > 0
    return fixed


def integrate(model, n, temperatures):
    """Mean over two atoms and three axes, including the zero-point motion."""
    # Time reversal pairs q with 1-q on each even midpoint grid.
    assert n % 2 == 0
    grid = np.indices((n // 2, n, n)).reshape(3, -1).T
    q = (grid + 0.5) / n
    eig = model.spectrum(q)  # calls model.matrices in bounded batches
    if not np.all(eig > 0):
        raise ArithmeticError("nonpositive squared frequency on a midpoint grid")
    omega = 2 * np.pi * 1e12 * np.sqrt(eig * 12 / MASS)
    zero = UNIT * hbar / (2 * MASS * atomic_mass * omega)
    u = np.array([(zero / np.tanh(hbar * omega / (2 * k * t))).mean() for t in temperatures])
    classical = UNIT * k * temperatures / (MASS * atomic_mass) * np.mean(1 / omega**2)
    assert np.all(u > classical) and np.all(u > zero.mean())
    if n == 8:
        # Independent normalization check via all q, site eigenvectors and Bose factors.
        d = model.matrices(np.vstack([q, 1 - q]))
        lam, vec = np.linalg.eigh(d)
        w = 2 * np.pi * 1e12 * np.sqrt(lam * 12 / MASS)
        occupation = 1 / np.expm1(hbar * w / (k * temperatures[-1]))
        local = np.einsum("qij,qj->i", abs(vec) ** 2, (0.5 + occupation) / w)
        mean = local.sum() * UNIT * hbar / (6 * n**3 * MASS * atomic_mass)
        np.testing.assert_allclose(mean, u[-1], rtol=1e-12)
    return np.stack([u, classical])


def predict(name, temperatures, full):
    model = parent(name)
    u8, u16, u32 = [integrate(model, n, temperatures) for n in (8, 16, 32)]
    estimate = 2 * u32 - u16
    change = np.max(abs(estimate[0] - (2 * u16 - u8)[0]))
    assert change < 1.6
    if full:
        fine = 2 * integrate(model, 64, temperatures) - u32
        check = np.max(abs(fine[0] - estimate[0]))
        assert check < 0.2
        print(f"{name:6s} extra 32/64 grid check, maximum change {check:.4f}")
    print(
        f"{name:6s} last raw grid at {temperatures[-1]} K {u32[0, -1]:.3f}, "
        f"max extrapolation change {change:.4f}"
    )
    return estimate


def compare(name, prediction, experiment):
    delta = prediction - experiment
    print(
        f"{name:6s} mean error {delta.mean():+8.3f}  MAE {abs(delta).mean():7.3f}  "
        f"RMSE {np.sqrt(np.mean(delta**2)):7.3f}  hottest {delta[-1]:+8.3f}"
    )


def main(full=False):
    with DATA.open(newline="") as stream:
        rows = list(csv.DictReader(stream))

    def column(key):
        return np.array([float(row[key]) for row in rows])

    temp = column("calibrated_K")
    wilson = column("wilson")
    assert len(rows) == 11 and np.all(np.diff(temp) >= 0)
    assert list(temp[[0, 2, 3, -1]]) == [116, 299, 299, 973]
    assert np.all(column("wilson_su") > 0) and wilson[3] - wilson[2] == 53
    compare("HPC", column("paper_hpc"), wilson)
    predictions = {}
    for name in FIELDS:
        quantum, classical = predict(name, temp, full)
        assert np.all(np.diff(quantum) >= 0) and quantum[2] == quantum[3]
        np.testing.assert_allclose(quantum, column(name), rtol=0, atol=0.001)
        compare(name, quantum, wilson)
        predictions[name] = np.stack([quantum, classical])
    # Post hoc diagnostics. Neither comparison sets a force scale.
    for left, right in (("gp6", "gp8"), ("gp", "gp8")):
        gap = (predictions[left] - predictions[right])[:, -1]
        print(f"{left} minus {right} at 973 K, quantum {gap[0]:.3f}, classical {gap[1]:.3f}")
        assert abs(gap[0] - gap[1]) < 0.2
    assert all(v[0, -1] < wilson[-1] for v in predictions.values())

    # Keep the physical length scale identical for the two attenuation factors.
    # These are hypothetical Gaussian factors, not measured ionic amplitudes.
    u = np.array([wilson[-1], predictions["gp6"][0, -1]])
    variance = 3 * (2 * np.pi / column("a_A")[-1]) ** 2 * u * 1e-6
    print("973 K, Wilson and gp6: 111 phase variance", variance)
    print("777 Gaussian attenuation", np.exp(-0.5 * 7**2 * variance))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also check a 64^3 midpoint grid")
    main(parser.parse_args().full)
