"""Verify the silicon phase boundaries, or search for a proof for another diamond model."""

import argparse
import json
import lzma
from pathlib import Path

import numpy as np

from offpath import from_phonopy, load_phonopy
from offpath.stability import Hessian, verify_vertex

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/stability"
FILES = {
    "nims": ROOT / "data/examples/149.yaml.xz",
    "si32": ROOT / "data/cp2k/silicon/phonopy_params.yaml",
    "si108": ROOT / "data/cp2k/silicon/108/phonopy_params.yaml",
}


def check(path, tag, directory, radius=None):
    raw = from_phonopy(load_phonopy(path))
    model = Hessian.from_model(raw)
    delta = model.model().c - raw.c
    print(tag, "on-site shift", model.onsite_shift, "× 10⁻⁹ THz²")
    print(
        "estimated uniform ||ΔD||₂ upper bound", np.linalg.norm(delta, axis=(1, 2), ord=2).sum()
    )
    print("transverse eigenvalues L, X", *(float(x) for x in model.limits))
    for name, vertex in model.vertices().items():
        file = directory / f"{tag}-{name}.json.xz"
        if radius is not None:
            from gram import construct

            record = construct(model, name, radius)
        else:
            with lzma.open(file) as stream:
                record = json.load(stream)
        n = verify_vertex(model, name, record)
        if radius is not None:
            with lzma.open(file, "xt") as stream:
                json.dump(record, stream)
        print(name, tuple(map(float, vertex)), n, "sites, certified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=FILES)
    parser.add_argument("--model", type=Path, help="another two-site diamond Phonopy file")
    parser.add_argument(
        "--proofs", type=Path, help="directory to verify, or new output with --build"
    )
    parser.add_argument("--build", action="store_true", help="find new rational Gram matrices")
    parser.add_argument("--radius-squared", type=int, help="patch cutoff in (a/4)²")
    args = parser.parse_args()
    if args.model and (args.case or not args.proofs):
        parser.error("use --model with --proofs and without --case")
    if args.radius_squared is not None and not args.build:
        parser.error("--radius-squared requires --build")
    if args.build:
        if not args.proofs:
            parser.error("choose a new output directory with --proofs")
        args.proofs.mkdir(parents=True)
    cases = {"custom": args.model} if args.model else FILES
    for name, file in cases.items():
        if not args.case or args.case == name:
            radius = (
                args.radius_squared
                if args.radius_squared is not None
                else (27 if name == "si108" else 12)
            )
            check(file, name, args.proofs or DATA, radius if args.build else None)
