"""Machine-readable command line for a single finite model."""

import argparse
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

from . import from_phonopy, load_phonopy, path_scan, search, square, symmetry_path
from .cell import smallest_cell


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="square, control or a self-contained VASP Phonopy YAML")
    parser.add_argument(
        "--short-range", action="store_true", help="explicitly omit non-analytic corrections"
    )
    parser.add_argument(
        "--threshold", type=float, help="positive imaginary-frequency magnitude in THz"
    )
    parser.add_argument(
        "--budget", type=int, default=4096, help="maximum torus search evaluations"
    )
    parser.add_argument("--points", type=int, default=101, help="samples per symmetry segment")
    parser.add_argument(
        "--prove-path", action="store_true", help="interval proof on full line segments"
    )
    parser.add_argument(
        "--prove-volume", action="store_true", help="interval proof on the full torus"
    )
    parser.add_argument("--max-boxes", type=int, default=4096)
    parser.add_argument("--cell", type=Path, help="new output folder for a minimum-index mode")
    parser.add_argument("--max-index", type=int, default=10)
    parser.add_argument(
        "--amplitude", type=float, default=0.05, help="maximum atomic shift in Angstrom"
    )
    parser.add_argument(
        "--prove-cell", action="store_true", help="verify the witness and every lower order"
    )
    args = parser.parse_args()
    toy = args.input in ("square", "control")
    if args.prove_cell and not args.cell:
        parser.error("--prove-cell requires --cell")
    if toy and args.cell:
        parser.error("cell export requires a crystal")
    if not toy and not args.short_range:
        parser.error("use --short-range to explicitly exclude non-analytic corrections")
    tol = args.threshold if args.threshold is not None else (0.1 if toy else 0.5)
    info = {"input": args.input, "threshold_thz": tol}
    proof = args.prove_path or args.prove_cell or args.prove_volume
    try:
        if proof:
            from .proof import certify, verify_minimum, verify_witness
        if toy:
            model = square(hidden=args.input == "square")
        else:
            source = Path(args.input)
            info["sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
            info["nac"] = "excluded"
            model = from_phonopy(load_phonopy(source))
        path = symmetry_path(model)
        info["path"] = asdict(path_scan(model, tol, points=args.points, path=path))
        scan = search(model, tol, budget=args.budget)
        info["search"] = asdict(scan)
        if proof and scan.status == "witness":
            info["verified_witness"] = verify_witness(model, scan.q, tol)
        if args.prove_path:
            info["path_proof"] = certify(model, tol, path=path, max_boxes=args.max_boxes)
        if args.prove_volume:
            info["volume_proof"] = certify(model, tol, max_boxes=args.max_boxes)
        if args.cell:
            frozen = smallest_cell(
                model, tol, max_index=args.max_index, amplitude=args.amplitude
            )
            info["cell"] = {"status": "unresolved", "max_index": args.max_index}
            if frozen:
                m, n = frozen.numerator, frozen.index
                info["cell"] = {
                    "status": "witness",
                    "index": n,
                    "numerator": m,
                    "frequency_thz": frozen.frequency_thz,
                    "matrix": frozen.matrix.tolist(),
                    "amplitude_angstrom": args.amplitude,
                    "atoms": len(frozen.sites),
                }
                if args.prove_cell:
                    info["cell_proof"] = verify_minimum(model, m, n, tol)
                frozen.write(args.cell)
                (args.cell / "mode.json").write_text(
                    json.dumps(info, indent=2, allow_nan=False) + "\n"
                )
    except (ImportError, ValueError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(info, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
