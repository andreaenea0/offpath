"""Six mixed-order q points versus a uniform mesh. Offline exact rank checks."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from offpath import Model, from_phonopy, load_phonopy, signed_frequency
from offpath.cell import kernel
from offpath.sampling import SamplingPlan

DATA = Path(__file__).resolve().parents[1] / "data"
RADII = {6340: ("7.087", "7.66295", "7.66296"), 2951: ("8.193", "8.24272", "8.24273")}
MIXED = ((0, 0, 0, 1), (0, 1, 1, 3), (1, 0, -1, 3), (1, 1, -1, 3), (1, -1, 0, 3), (1, -1, 1, 4))
CUBE = tuple((*v, 3) for v in product(range(3), repeat=3))


def phonopy_matrices(ph, points):
    """Use Phonopy directly as the numerical oracle. Undo the basis phase."""
    out = []
    for q in points:
        ph.dynamical_matrix.run(q)
        d = ph.dynamical_matrix.dynamical_matrix * ph.unit_conversion_factor**2
        u = np.repeat(np.exp(2j * np.pi * (ph.primitive.scaled_positions @ q)), 3)
        out.append(u[:, None] * d * u.conj())
    return np.array(out)


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def check(i):
    radius, lo, hi = RADII[i]
    record = json.loads((DATA / f"proofs/{i}.json").read_text())
    source = DATA / f"examples/{i}.yaml.xz"
    require(
        hashlib.sha256(source.read_bytes()).hexdigest() == record["input_sha256"], "bad source"
    )
    ph = load_phonopy(source)
    crystal = from_phonopy(ph).crystal
    plan = SamplingPlan(crystal, radius, MIXED)
    cert = plan.report(bounds=("0.38", "13.6"))
    require(cert["full_rank"] and cert["bounds_proved"], "singular or ill conditioned")
    require(len(plan.support[0, 0]) == 11, "lower bound not established")
    mesh = SamplingPlan(crystal, radius, CUBE)
    comparison = mesh.report()
    require(comparison["full_rank"] == (i == 6340), "unexpected uniform rank")
    larger = SamplingPlan(crystal, lo, MIXED).report()
    failed = SamplingPlan(crystal, hi, MIXED).report()
    require(
        larger["full_rank"] and not failed["full_rank"] and failed["largest_support"] >= 12,
        "radius stress test failed",
    )
    holdout = np.random.default_rng(42).uniform(-0.5, 0.5, size=(128, 3))
    observed = phonopy_matrices(ph, plan.points)
    model, residual = plan.fit(observed)
    expected = phonopy_matrices(ph, holdout)
    error = float(np.max(abs(expected - model.matrices(holdout))))
    require(max(error, residual) < 1e-8, "Phonopy round trip failed")
    # Deliberately omit the outermost shell, refit exactly the same observations.
    short_radius = {6340: "7.086", 2951: "8.192"}[i]
    short = SamplingPlan(crystal, short_radius, MIXED)
    misspecified, miss = short.fit(observed)
    relative = float(
        np.linalg.norm(expected - misspecified.matrices(holdout)) / np.linalg.norm(expected)
    )
    q = np.array(record["numerator"]) / record["index"]
    nu = float(signed_frequency(misspecified.lowest(q)))
    if i == 2951:
        require(
            relative < 0.003 and nu > -0.5 and model.lowest(q) < -0.25, "cutoff control changed"
        )
    record = {
        "omitted_shell": {
            "cutoff_angstrom": short_radius,
            "max_training_error_thz2": miss,
            "relative_holdout_frobenius": relative,
            "original_q": q.tolist(),
            "refit_thz": nu,
            "full_thz": float(signed_frequency(model.lowest(q))),
        },
        "mp_id": i,
        "radius_angstrom": radius,
        "mixed": cert,
        "uniform": comparison,
        "max_entry_error_thz2": {"fit": residual, "holdout": error},
        "full_rank_through_angstrom": lo,
        "singular_at_angstrom": hi,
        "first_failing_pair": failed["deficient_pairs"][0][:2],
    }
    if i == 2951:
        # This adversarial control is in the support class, not a DFT prediction.
        rows = plan.support[4, 7]
        changes = ((-1, 1), (2, -1))
        require(all((0, 0, z) in rows for z, _ in changes), "missing oxygen images")
        c = np.zeros_like(model.c)
        lut = {tuple(v): j for j, v in enumerate(model.r)}
        for z, sign in changes:
            c[lut[0, 0, z], 12, 21] = sign
            c[lut[0, 0, -z], 21, 12] = sign
        blind = Model(model.r, c, crystal)
        recovered, _ = plan.fit(blind.matrices(plan.points))
        uniform_signal = float(abs(blind.matrices(mesh.points)).max())
        mixed_signal = float(abs(blind.matrices(plan.points)).max())
        err = float(abs(recovered.c - blind.c).max())
        require(
            uniform_signal < 1e-12 and mixed_signal > 1.4 and err < 1e-12, "blind pair check"
        )
        record["synthetic_control"] = {
            "uniform_signal": uniform_signal,
            "mixed_signal": mixed_signal,
            "max_coefficient_error": err,
        }
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = {
        "probes": MIXED,
        "supercells": [kernel(m, n)[0].tolist() for *m, n in MIXED],
        "gram_bounds": ["0.38", "13.6"],
        "holdout_points": 128,
        "results": [check(i) for i in RADII],
    }
    output = json.dumps(result, indent=2, allow_nan=False)
    print(output)
    if args.write:
        (DATA / "tomography.json").write_text(output + "\n")


if __name__ == "__main__":
    main()
