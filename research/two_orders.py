"""Prospective 111+333 tests, symmetric-law controls and a verified ambiguity."""

import argparse
import csv
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx
from recoil_carbon import GAIN, LATTICE, characteristic, covariance, modes

from offpath.orders import gaussian, symmetric

DATA = Path(__file__).resolve().parents[1] / "data/carbon/two-orders.csv"
NEW = {"gp6": 3.576324, "gl": 3.518980}
EPS = 1e-5
NODES = ((-120, -95, -15, -10, 20, 25), (-110, -65, -25, -15, 10, 20))
ORDERS = (1, 3, 5)


def verify_ambiguity(f, variance, phase_variance, masses):
    """Prove feasibility on a box around the numerical data with Arb.

    The opposite order is fixed in advance of the solve. The twelve centres
    were selected by a numerical search. All mixture weights are then enclosed.
    """
    with ctx.workprec(192):
        heavy = arb("13.00335483507")
        contrast = -(heavy - 12) / (heavy + 12) / 256
        scale = arb(1) / 20
        # Treat the computed binary projected variances as fixed real inputs.
        # This certifies the forward moments of a specified Gaussian mixture,
        # not the diagonalisation that generated its variances.
        v = [arb(float(x)) for x in phase_variance]
        w = [1 / (arb(12) if m == 12 else heavy) for m in masses]
        total = sum(w)
        w = [x / total for x in w]
        assert abs(sum(w[::2]) - sum(w[1::2]) + contrast) < arb("1e-40")
        for i in (0, 1):
            avg = sum(x * y for x, y in zip(w[i::2], v[i::2], strict=True)) / sum(w[i::2])
            assert abs(avg - float(variance[i])) < arb("1e-12")
        for n, value in zip(ORDERS, f, strict=True):
            terms = [u * (-n * n * x / 2).exp() for u, x in zip(w, v, strict=True)]
            assert abs(sum(terms[::2]) - float(value.real)) < arb("1e-12")
            assert abs((-1) ** ((n + 1) // 2) * sum(terms[1::2]) - float(value.imag)) < arb(
                "1e-12"
            )
        reference = sum(u * (-8 * x).exp() for u, x in zip(w, v, strict=True))
        fourth = []
        columns = []
        target = []
        for i, centres in enumerate(NODES):
            m = (1 + (-1) ** i * contrast) / 2
            target.extend([m, arb(0), m * arb(float(variance[i]), 1e-9)])
            for center in centres:
                h = arb(center) / 100
                theta = h - i * arb.pi() / 2
                col = [arb(0)] * 6
                col[3 * i : 3 * i + 3] = [arb(1), h, h * h + scale * scale]
                for real in (True, False):
                    for n in ORDERS:
                        phase = n * theta
                        wave = phase.cos() if real else phase.sin()
                        col.append(wave * (-n * n * scale * scale / 2).exp())
                columns.append(col)
                fourth.append((4 * h).cos() * (-8 * scale * scale).exp())
        target.extend(arb(float(v), EPS) for v in np.r_[f.real, f.imag])
        a = arb_mat(columns).transpose()
        # First enclose the inverse on point nodes, then propagate the data
        # box. Eliminating with the box on the right would inflate radii.
        inverse = a.inv()
        rhs = arb_mat(12, 1, target)
        sol = inverse * rhs
        # Compose before propagating the box so each independent datum
        # occurs only once in the fourth-order prediction.
        alternative = (arb_mat([fourth]) * inverse * rhs)[0, 0]
        if not (reference - alternative > arb("0.0007")):
            raise ArithmeticError("fourth order separation failed")
        print("Re F444, Gaussian", float(reference), "alternative", alternative)
        if not all(sol[i, 0] > 0 for i in range(12)):
            raise ArithmeticError("could not certify positive weights")
        print(
            "opposite-order box, minimum weight exceeds",
            min(float(sol[i, 0].lower()) for i in range(12)),
        )


def infer(f):
    def scaled(bounds):
        return np.asarray(bounds) / GAIN

    one = scaled((2 * (f[0].real - EPS) - 1, 1 + 2 * (f[0].imag + EPS)))
    return {
        "one": one,
        "gaussian": scaled(gaussian(*f[:2], error=EPS)),
        "even2": scaled(symmetric(*f[:2], error=EPS)),
        "even3": scaled(symmetric(*f, error=EPS)),
    }


def evaluate(name, n, a, temp, masses, cov):
    g = np.repeat(np.asarray(ORDERS)[:, None], 3, axis=1)
    f = characteristic(g, cov, masses, a)
    phase_variance = cov.sum((1, 2)) * (2 * np.pi / a) ** 2
    var = np.array([np.average(phase_variance[i::2], weights=1 / masses[i::2]) for i in (0, 1)])
    # Independent channel sums, without an orbit or site average.
    weights = (1 / masses) / np.sum(1 / masses)
    direct = []
    for k in ORDERS:
        attenuated = weights * np.exp(-0.5 * k * k * phase_variance)
        direct.append(attenuated[::2].sum() + (-1j) ** k * attenuated[1::2].sum())
    np.testing.assert_allclose(f, direct, rtol=0, atol=2e-14)
    eta = 2 / n**3
    twin = np.array([-1j, 1j, -1j]) * f.conj()
    bounds = infer(f)
    reflected = infer(twin)
    mixed = infer((f + twin) / 2)
    row = {
        "model": name,
        "sites": 2 * n**3,
        "temperature_K": temp,
        "eta": eta,
        "var_A": var[0],
        "var_B": var[1],
        "re4": float(characteristic(np.full((1, 3), 4), cov, masses, a)[0].real),
    }
    for k, coef in zip(ORDERS, f, strict=True):
        row[f"re{k}"] = coef.real
        row[f"im{k}"] = coef.imag
    for tag, (lo, hi) in bounds.items():
        np.testing.assert_allclose(reflected[tag], [-hi, -lo], atol=1e-11, rtol=0)
        assert mixed[tag][0] <= 0 <= mixed[tag][1] and lo <= eta <= hi
        row[tag + "_lower"] = lo
        row[tag + "_upper"] = hi
    lo, hi = bounds["gaussian"]
    print(
        f"{name} {temp} K: Gaussian [{lo:.8f}, {hi:.8f}], "
        f"symmetric lower bounds {bounds['even2'][0]:+.8f}, {bounds['even3'][0]:+.8f}"
    )
    if name in NEW:
        assert bounds["one"][0] < 0 < bounds["one"][1]
        assert lo > 0.006 and hi - lo < 0.003
    if n == 8 and temp == 1200:
        verify_ambiguity(f, var, phase_variance, masses)
    return row


def run(output=None):
    rows = []
    for name, a in {**NEW, **LATTICE}.items():
        n = 6 if name in NEW else 8
        omega, v, mass = modes(name, n)
        for temp in (300, 1200):
            rows.append(evaluate(name, n, a, temp, mass, covariance(omega, v, mass, temp)))
    if output:
        with output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    else:
        with DATA.open(newline="") as stream:
            for saved, row in zip(csv.DictReader(stream), rows, strict=True):
                assert row.keys() == saved.keys() and row["model"] == saved["model"]
                for key in row.keys() - {"model"}:
                    np.testing.assert_allclose(row[key], float(saved[key]), atol=1e-10, rtol=0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv", type=Path, help="write rows instead of comparing with archived values"
    )
    run(parser.parse_args().csv)
