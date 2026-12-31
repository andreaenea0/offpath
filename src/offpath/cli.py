"""Machine-readable command line for a single finite model."""

import argparse
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

from . import from_phonopy, load_phonopy, path_scan, search, square, symmetry_path
from .aliasing import SourceGrid, source_matrix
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
    parser.add_argument(
        "--prove-grid",
        action="store_true",
        help="check whether the source supercell forces a hit",
    )
    parser.add_argument(
        "--audit-forces",
        action="store_true",
        help="test a common force offset estimated from opposite displacements at the cell (or scan) wavevector",
    )
    parser.add_argument(
        "--design-cell",
        action="store_true",
        help="maximise image distance at fixed index with an opposite q pair (index 3–8)",
    )
    parser.add_argument(
        "--include-q",
        nargs=4,
        type=int,
        metavar=("H", "K", "L", "N"),
        help="require (H,K,L)/N in the design",
    )
    parser.add_argument(
        "--audit-axes",
        action="store_true",
        help="report same-site skew fractions and best fixed-axis errors on the source cell",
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
    if args.include_q and not args.design_cell:
        parser.error("--include-q requires --design-cell")
    if toy and args.design_cell:
        parser.error("cell design requires a crystal")
    if args.prove_cell and not args.cell:
        parser.error("--prove-cell requires --cell")
    if toy and args.audit_axes:
        parser.error("the axis audit requires a crystal")
    if toy and args.audit_forces:
        parser.error("the force audit requires a crystal")
    if toy and args.prove_grid:
        parser.error("the source grid requires a crystal")
    if toy and args.cell:
        parser.error("cell export requires a crystal")
    if not toy and not args.short_range:
        parser.error("use --short-range to explicitly exclude non-analytic corrections")
    tol = args.threshold if args.threshold is not None else (0.1 if toy else 0.5)
    info = {"input": args.input, "threshold_thz": tol}
    proof = args.prove_path or args.prove_cell or args.prove_volume or args.prove_grid
    try:
        if proof:
            from .proof import certify, verify_minimum, verify_witness
        if toy:
            model = square(hidden=args.input == "square")
        else:
            source = Path(args.input)
            info["sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
            info["nac"] = "excluded"
            ph = load_phonopy(source)
            model = from_phonopy(ph)
            grid = SourceGrid(source_matrix(ph))
            if args.audit_axes:
                from .axial import site_audit

                info["sites"] = site_audit(ph)
            if args.design_cell:
                from .design import design_cell, nested_cell

                q = args.include_q
                info["design"] = design_cell(
                    ph.primitive.cell, grid, require=(q[:3], q[3]) if q else None
                )
                if q:
                    info["design"]["required_q"] = q
                    nested = SourceGrid(nested_cell(grid, q[:3], q[3]))
                    info["design"]["retain_all"] = {
                        "index": nested.index,
                        "matrix": nested.matrix.tolist(),
                    }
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
        frozen = None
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
                info["source"] = grid.report(model, tol, witness=(m, n), prove=args.prove_grid)
        if args.audit_forces:
            from .forces import offset_test

            q = [x / n for x in m] if frozen else scan.q
            info["forces"] = offset_test(source, q)
        if frozen:
            frozen.write(args.cell)
            (args.cell / "mode.json").write_text(
                json.dumps(info, indent=2, allow_nan=False) + "\n"
            )
        if not toy and frozen is None:
            info["source"] = grid.report(model, tol, prove=args.prove_grid)
    except (ImportError, ValueError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(info, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
