"""Rebuild or replay the path and minimum-index proofs. No network access."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from offpath import Model, from_phonopy, load_phonopy, symmetry_path
from offpath.cell import smallest_cell
from offpath.phonons import compare
from offpath.proof import certify, verify_minimum, verify_window, verify_witness

DATA = Path(__file__).resolve().parents[1] / "data"
CASES = [6340, 2951, 23018]
TOL = 0.5


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(i):
    path = DATA / "examples" / f"{i}.yaml.xz"
    ph = load_phonopy(path)
    model = from_phonopy(ph)
    sample = np.random.default_rng(2026).random((64, 3))
    diff = compare(ph, model, sample)
    if diff > 1e-8:
        raise ValueError("disagreement with Phonopy")
    cell = smallest_cell(model, TOL)
    if cell is None:
        raise ValueError("missing witness")
    archive = DATA / "proofs" / f"{i}.npz"
    np.savez_compressed(archive, r=model.r, c=model.c)
    return {
        "model_sha256": sha(archive),
        "input_sha256": sha(path),
        "mp_id": i,
        "max_error_thz2": diff,
        "path": symmetry_path(model),
        "numerator": cell.numerator,
        "index": cell.index,
        "cell_matrix": cell.matrix.tolist(),
        "frequency_thz": cell.frequency_thz,
    }


def replay(record, *, window=None):
    """Check a fixed threshold or an entire closed interval of thresholds."""
    i = record["mp_id"]
    archive = DATA / "proofs" / f"{i}.npz"
    if record["model_sha256"] != sha(archive) or record["input_sha256"] != sha(
        DATA / "examples" / f"{i}.yaml.xz"
    ):
        raise ValueError("hash mismatch")
    with np.load(archive, allow_pickle=False) as arrays:
        m = Model(arrays["r"], arrays["c"])
    n = record["index"]
    r = record["numerator"]
    s = np.array(record["cell_matrix"], dtype=int)
    if round(np.linalg.det(s)) != n or np.any(s @ r % n):
        raise ValueError("inconsistent supercell")
    if window is not None:
        result = verify_window(m, record["path"], r, n, *window)
        if result["status"] != "certified" or not verify_witness(
            m, [1, 1, -2], result["upper_bound_thz"], 8
        ):
            raise RuntimeError(f"inconclusive threshold window for mp-{i}")
        return {**result, "grid_witness": True}
    path = certify(m, TOL, path=record["path"])
    minimum = verify_minimum(m, r, n, TOL)
    grid = verify_witness(m, [1, 1, -2], TOL, 8)
    if path["status"] != "certified" or minimum["status"] != "certified" or not grid:
        raise RuntimeError(f"inconclusive result for mp-{i}")
    return {"path": path, "minimum": minimum, "grid_witness": grid}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--rebuild", action="store_true", help="replace frozen coefficients from Phonopy"
    )
    parser.add_argument(
        "--window",
        nargs=2,
        type=float,
        metavar=("LO", "HI"),
        help="verify the same path exclusion, minimum order and witnesses for all LO ≤ τ ≤ HI (THz)",
    )
    parser.add_argument("--case", type=int, choices=CASES)
    args = parser.parse_args()
    if args.rebuild and args.window:
        parser.error("rebuild the standard archives separately before checking a window")
    for i in [args.case] if args.case else CASES:
        file = DATA / "proofs" / f"{i}.json"
        record = build(i) if args.rebuild else json.loads(file.read_text())
        result = replay(record, window=args.window)
        if args.rebuild:
            record["verification"] = result
            file.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
        elif args.window is None and result != record["verification"]:
            raise ValueError("replay does not agree with recorded proof")
        print(f"mp-{i}", result, flush=True)
