"""Reproduce the two non-uniqueness results on exact archived Fourier models."""

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import spglib
from flint import acb_mat, arb, ctx

from offpath import Model, load_phonopy, signed_frequency
from offpath.aliasing import PathLift, SourceGrid, source_matrix
from offpath.cell import grid_order, kernel
from offpath.proof import _complex, _positive, _Series

DATA = Path(__file__).resolve().parents[1] / "data"
PLANES = ((0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1))
MICROS = {6340: 658437, 2951: 47494, 23018: 64523}
SCALE = 10**6


def gain(lift, m, n):
    """Enclose the polynomial at a rational point. Avoid removable singularities."""
    result = arb(1)
    for a, d in zip(lift.normals.tolist(), lift.orders):
        t = sum(x * y for x, y in zip(a, m)) % n
        if not t:
            return arb(0)
        if d * t % n:
            x = arb(t) / n
            result *= 1 - ((d * x).sin_pi() / (d * x.sin_pi())) ** 2
    return result


def check_symmetry(primitive, lift):
    """A rotation must permute the factors, allowing signs of the normals."""
    p = primitive
    sym = spglib.get_symmetry_dataset((p.cell, p.scaled_positions, p.numbers), symprec=1e-5)

    def factors(r):
        return sorted(
            (min(tuple(a), tuple(-a)), d) for a, d in zip(lift.normals @ r.T, lift.orders)
        )

    expected = factors(np.eye(3, dtype=int))
    if sym.number != 15 or any(factors(r) != expected for r in sym.rotations):
        raise ValueError("the perturbation violates the expected symmetry")


def certify_shift(model, lift, m, n, micros):
    """Prove that the smallest eligible index increases by one, nearly optimally."""
    kernel(m, n)
    kernel(m, n + 1)
    series = _Series(model)
    delta = arb(micros) / SCALE
    cutoff = arb(1) / 4

    def at(r, k):
        return series.value([arb(x) / k for x in r])

    def crosses(k, extra):
        _, v = model.mode(np.array(m) / k)
        col = acb_mat([[_complex(z)] for z in v])
        row = col.conjugate().transpose()
        return (
            (row * at(m, k) * col)[0, 0].real + (cutoff + extra) * (row * col)[0, 0].real
        ) < 0

    if not crosses(n, arb(micros - 1) / SCALE):
        raise ArithmeticError("lower bound on perturbation unresolved")
    # Also certify every slider value up to the displayed 0.8 for mp-6340.
    ceiling = arb(4) / 5 if micros == MICROS[6340] else delta
    if not crosses(n + 1, ceiling * gain(lift, m, n + 1)):
        raise ArithmeticError("new witness unresolved")
    counts = []
    for k in range(1, n + 1):
        count = 0
        for r in grid_order(k):
            # Below n the unperturbed bound suffices, as the shift is PSD.
            shift = cutoff if k < n else cutoff + delta * gain(lift, r, k)
            if not _positive(at(r, k), shift):
                raise ArithmeticError(f"inconclusive exclusion at {r}/{k}")
            count += 1
        counts.append(count)
    return counts


def check(i):
    path = DATA / "proofs" / f"{i}.json"
    record = json.loads(path.read_text())
    source = DATA / "examples" / f"{i}.yaml.xz"
    archive = path.with_suffix(".npz")
    for p, key in [(source, "input_sha256"), (archive, "model_sha256")]:
        if hashlib.sha256(p.read_bytes()).hexdigest() != record[key]:
            raise ValueError(f"{p} hash mismatch")
    with np.load(archive, allow_pickle=False) as arrays:
        model = Model(arrays["r"], arrays["c"])
    ph = load_phonopy(source)
    grid = SourceGrid(source_matrix(ph))
    m, n = record["numerator"], record["index"]
    info = grid.report(model, 0.5, witness=(m, n), prove=True)
    if not info["point"]["opposite_global_verdict_proved"]:
        raise ArithmeticError("opposite verdict unresolved")
    lift = PathLift(PLANES, m, n)
    check_symmetry(ph.primitive, lift)
    micros = MICROS[i]
    path_error = lift.path_bound(record["path"]) * Fraction(
        800000 if i == 6340 else micros, SCALE
    )
    if not lift.fixes(grid) or path_error >= Fraction(1, 10**26):
        raise ArithmeticError(f"grid or path not preserved, bound {float(path_error)}")
    with ctx.workprec(100):
        counts = certify_shift(model, lift, m, n, micros)
    q = np.array(m) / (n + 1)
    new_freq = signed_frequency(model.lowest(q) + float(lift.gain(q)) * micros / SCALE)
    return {
        "mp_id": i,
        "model_sha256": record["model_sha256"],
        "source": info,
        "lift": {
            "normals": PLANES,
            "orders": lift.orders,
            "perturbation_bracket_micro_thz2": [micros - 1, micros],
            "path_error_below_thz2": 1e-26,
            "original_index": n,
            "new_index": n + 1,
            "new_numerator": m,
            "new_thz": float(new_freq),
            "exclusions_by_order": counts,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--case", type=int, choices=list(MICROS))
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    reports = []
    for i in [args.case] if args.case else MICROS:
        result = check(i)
        print(json.dumps(result, allow_nan=False), flush=True)
        reports.append(result)
    if args.write:
        (DATA / "identifiability.json").write_text(
            json.dumps(reports, indent=2, allow_nan=False) + "\n"
        )
