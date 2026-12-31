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


# Fixed supports chosen by exploratory nonnegative moment fits.
# Keys give eta times 4096. Centres are in hundredths of a radian.
FOUR_NODES = {
    "gp8": {
        0: ((-151, -150, -38, -37, -6, -5, 26, 27), (-49, -48, -11, -10, 23, 24)),
        -1: ((-198, -197, -42, -41, -7, -6, 26, 27), (-49, -48, -10, -9, 23, 24)),
        -16: ((-145, -144, -37, -36, -8, -7, 24, 25), (-71, -70, -15, -14, 20, 21)),
    },
    "mp-66": {
        0: ((-115, -114, -33, -32, -4, -3, 28, 29), (-49, -48, -11, -10, 23, 24)),
        -1: ((-132, -131, -36, -35, -5, -4, 27, 28), (-49, -48, -11, -10, 23, 24)),
        -16: ((-127, -126, -27, -26, -4, -3, 26, 27), (-70, -69, -15, -14, 20, 21)),
    },
}


def positive_fit(centres, scale, contrast, variances, orders, real, imag):
    """Enclose the unique joint weights for given component locations."""
    columns = []
    fourth = []
    target = []
    for i, group in enumerate(centres):
        m = (1 + (-1) ** i * contrast) / 2
        target.extend([m, arb(0), m * variances[i]])
        for center in group:
            h = arb(center) / 100
            theta = h - i * arb.pi() / 2
            col = [arb(0)] * 6
            col[3 * i : 3 * i + 3] = [arb(1), h, h * h + scale * scale]
            for part in ("real", "imag"):
                for n in orders:
                    phase = n * theta
                    wave = phase.cos() if part == "real" else phase.sin()
                    col.append(wave * (-n * n * scale * scale / 2).exp())
            columns.append(col)
            fourth.append((4 * h).cos() * (-8 * scale * scale).exp())
    target.extend(real)
    target.extend(imag)
    size = len(target)
    inverse = arb_mat(columns).transpose().inv()
    rhs = arb_mat(size, 1, target)
    sol = inverse * rhs
    # Compose before propagating the box so each independent datum
    # occurs only once in the fourth-order prediction.
    alternative = (arb_mat([fourth]) * inverse * rhs)[0, 0]
    if not all(sol[i, 0] > arb("0.00002") for i in range(size)):
        raise ArithmeticError("could not certify positive weights")
    print("minimum joint weight", min(float(sol[i, 0].lower()) for i in range(size)))
    return alternative


def verify_ambiguity(name, f, variance, phase_variance, masses, re4):
    """Verify exact and finite-error alternatives on the two hot samples."""
    with ctx.workprec(192):
        heavy = arb("13.00335483507")
        gain = (heavy - 12) / (heavy + 12)
        # Treat computed binary projected variances as fixed real inputs.
        # This certifies the forward moments of a specified Gaussian mixture,
        # not the diagonalisation that generated its variances.
        v = [arb(float(x)) for x in phase_variance]
        w = [1 / (arb(12) if m == 12 else heavy) for m in masses]
        total = sum(w)
        w = [x / total for x in w]
        assert abs(sum(w[::2]) - sum(w[1::2]) - gain / 256) < arb("1e-40")
        exact_var = []
        for i in (0, 1):
            avg = sum(x * y for x, y in zip(w[i::2], v[i::2], strict=True)) / sum(w[i::2])
            assert abs(avg - float(variance[i])) < arb("1e-12")
            exact_var.append(avg)
        real, imag = [], []
        for n, value in zip(ORDERS, f, strict=True):
            terms = [u * (-n * n * x / 2).exp() for u, x in zip(w, v, strict=True)]
            real.append(sum(terms[::2]))
            imag.append((-1) ** ((n + 1) // 2) * sum(terms[1::2]))
            assert abs(real[-1] - float(value.real)) < arb("1e-12")
            assert abs(imag[-1] - float(value.imag)) < arb("1e-12")
        reference = sum(u * (-8 * x).exp() for u, x in zip(w, v, strict=True))
        assert abs(reference - re4) < arb("1e-12")
        alternative = positive_fit(
            NODES,
            arb(1) / 20,
            -gain / 256,
            [arb(float(x), 1e-9) for x in variance],
            ORDERS,
            [arb(float(x), EPS) for x in f.real],
            [arb(float(x), EPS) for x in f.imag],
        )
        if not (reference - alternative > arb("0.0007")):
            raise ArithmeticError("fourth order separation failed")
        print("Re F444, Gaussian", float(reference), "first alternative", alternative)

        # A different support can match even 444. The last construction
        # places both signals within one complex error disk per coefficient.
        real.insert(2, reference)
        imag.insert(2, arb(0))
        for multiplier, centres in FOUR_NODES[name].items():
            shift = arb(1) / 10**6 if multiplier == -16 else arb(0)
            dx = [x * shift for x in (9, 14, -11, 0)]
            dy = [y * shift for y in (-11, 4, 9, -14)]
            assert all(
                x * x + y * y < (arb(2) / 10**5) ** 2 for x, y in zip(dx, dy, strict=True)
            )
            print(f"four orders, eta={multiplier}/4096, shift unit {shift}")
            positive_fit(
                centres,
                arb(1) / 50,
                gain * multiplier / 4096,
                exact_var,
                (1, 3, 4, 5),
                [a + b for a, b in zip(real, dx, strict=True)],
                [a + b for a, b in zip(imag, dy, strict=True)],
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
        verify_ambiguity(name, f, var, phase_variance, masses, row["re4"])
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
                    # These inputs feed the ±1e-11 interval boxes in tetrahedral.py.
                    is_target = row["sites"] == 1024 and row["temperature_K"] == 1200
                    tolerance = (
                        8e-12 if is_target and key.startswith(("var_", "re", "im")) else 1e-10
                    )
                    np.testing.assert_allclose(
                        row[key], float(saved[key]), atol=tolerance, rtol=0
                    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv", type=Path, help="write rows instead of comparing with archived values"
    )
    run(parser.parse_args().csv)
