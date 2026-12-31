"""A mode fixed by the source cell. Recheck from a 360 × 360 real-space Hessian."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import phonopy

from offpath import from_phonopy, load_phonopy, symmetry_path
from offpath.aliasing import SourceGrid, source_matrix
from offpath.forces import offset_test
from offpath.proof import verify_window

DATA = Path(__file__).resolve().parents[1] / "data"
SOURCE = DATA / "examples/567913.yaml.xz"
M = (1, 1, 0)
Q = np.asarray(M) / 3


def folding(model, grid):
    """Check all eigenvalues plus the actual Bloch eigenvector, without shortest vectors."""
    full = phonopy.load(
        SOURCE,
        is_nac=False,
        symmetrize_fc=True,
        is_compact_fc=False,
        fc_calculator="traditional",
    )
    sc, pc = full.supercell, full.primitive
    masses = np.repeat(sc.masses, 3)
    h = full.force_constants.transpose(0, 2, 1, 3).reshape(len(masses), len(masses))
    h = h * full.unit_conversion_factor**2 / np.sqrt(np.outer(masses, masses))
    h = (h + h.T) / 2
    branches = np.sort(model.spectrum(grid.points).ravel())
    full_spectrum = np.linalg.eigvalsh(h)
    compact_gap = np.max(abs(full_spectrum - branches))
    error = np.max(
        abs(full_spectrum - np.sort(from_phonopy(full).spectrum(grid.points).ravel()))
    )
    ids = np.array([pc.p2p_map[j] for j in pc.s2p_map])
    shifts = sc.positions @ np.linalg.inv(pc.cell) - pc.scaled_positions[ids]
    if np.max(abs(shifts - np.rint(shifts))) > 1e-7:
        raise ValueError("ambiguous primitive-site images")
    lam, v = model.mode(Q)
    phases = np.exp(2j * np.pi * (np.rint(shifts) @ Q))
    wave = (v.reshape(-1, 3)[ids] * phases[:, None]).ravel() / np.sqrt(grid.index)
    residual = np.linalg.norm(h @ wave - lam * wave)
    if not (
        compact_gap < 1e-3
        and error < 1e-8
        and residual < 1e-8
        and abs(np.linalg.norm(wave) - 1) < 1e-12
    ):
        raise ArithmeticError(f"folding err {error} res {residual} norm {np.linalg.norm(wave)}")
    return {
        "dimension": len(h),
        "compact_full_max_delta_thz2": float(compact_gap),
        "max_spectrum_error_thz2": float(error),
        "normalized_mode_residual_thz2": float(residual),
    }


def rerun(points, calculator, nac):
    ph = phonopy.load(SOURCE, is_nac=nac != "off", fc_calculator=calculator, symmetrize_fc=True)
    if nac != "off":
        if ph.nac_params is None:
            raise ValueError("missing electrostatic data")
        ph.nac_params = {**ph.nac_params, "method": nac}
    ph.run_qpoints(np.vstack([points, Q]))
    branch = ph.qpoints.frequencies[:, 0]
    if not (np.all(np.isfinite(branch)) and min(branch[:-1]) > -1.41 and branch[-1] < -1.56):
        raise ArithmeticError(f"discrepancy not reproduced with {calculator} {nac}")
    return {
        "fit": calculator,
        "nac": nac,
        "path_sample_thz": float(min(branch[:-1])),
        "mode_thz": float(branch[-1]),
    }


def check():
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    with (DATA / "sources.csv").open() as f:
        if not any(row[0] == "567913" and row[-1] == digest for row in csv.reader(f)):
            raise ValueError("incorrect input digest")
    ph = load_phonopy(SOURCE)
    model = from_phonopy(ph)
    grid = SourceGrid(source_matrix(ph))
    path = symmetry_path(model)
    if not grid.contains(M, 3):
        raise ValueError("mode does not fold to the source cell")
    alt = from_phonopy(
        phonopy.load(SOURCE, is_nac=False, fc_calculator="symfc", symmetrize_fc=True)
    )
    other = verify_window(alt, path, M, 3, 1.41, 1.56)
    if other["status"] != "certified":
        raise ArithmeticError(str(other))
    window = verify_window(model, path, M, 3, 1.41, 2.3)
    if window["status"] != "certified":
        raise ArithmeticError("window unresolved")
    points = np.concatenate([np.linspace(u, v, 101) for (_, u), (_, v) in path])
    offsets = [
        offset_test(SOURCE, Q, calculator=c, jackknife=True) for c in ("traditional", "symfc")
    ]
    for model_for_test, case in zip((model, alt), offsets):
        if not (
            len(case["pairs"]) == 6
            and case["held_out_relative_error"] < 0.15
            and case["recentered_thz"] > 0
            and min(case["omit_one_center_thz"]) > -1.41
            and abs(case["raw_thz"] ** 2 + model_for_test.lowest(Q)) < 1e-8
        ):
            raise ArithmeticError("force sensitivity check failed")
    return {
        "offset_tests": offsets,
        "mp_id": 567913,
        "input_sha256": digest,
        "model": "short-range, traditional",
        "matrix": grid.matrix.tolist(),
        "numerator": M,
        "denominator": 3,
        "proof": window,
        "symfc_proof": other,
        "folding": folding(model, grid),
        "path_segments": len(path),
        "points_per_segment": 101,
        "numerical_checks": [
            rerun(points, c, nac)
            for c in ("traditional", "symfc")
            for nac in ("off", "gonze", "wang")
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps(check(), indent=2, allow_nan=False)
    print(output)
    if args.write:
        (DATA / "pinned.json").write_text(output + "\n")
