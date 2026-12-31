"""Audit Phonix v2026.03.28 cell metadata. Default replay needs only NumPy."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from offpath.aliasing import SourceGrid
from offpath.design import design_cell

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/phonix"
REV = "a2a9dfc422a088003b05a9dfd45396d0b233a872"
URL = f"https://huggingface.co/datasets/phonix-db/phonix-full/resolve/{REV}/subset_parquet/"
TABLE = DATA / "cells.csv.gz"
FIELDS = [
    "input_dir",
    "mp_id",
    "atoms_primitive",
    "atoms_supercell",
    "matrix_rows",
    "nonhalf_site_pair",
    "primitive_rows_angstrom",
]


def rebuild(cache, download):
    """Regenerate the small projection of the public, versioned metadata."""
    import pyarrow.parquet as pq

    rows = []
    missing = []
    manifest = (DATA / "SHA256SUMS").read_text().splitlines()
    if len(manifest) != 477:
        raise ValueError("incomplete manifest")
    cache.mkdir(parents=True, exist_ok=True)
    for line in manifest:
        sha, name = line.split()
        path = cache / name
        if not path.exists() and download:
            with urlopen(URL + name, timeout=120) as response:
                body = response.read()
            if hashlib.sha256(body).hexdigest() != sha:
                raise ValueError(f"source mismatch for {name}")
            path.write_bytes(body)
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"source mismatch for {name}")
        for r in pq.read_table(path).to_pylist():
            if any(r[k] is None for k in ("natoms_prim", "natoms_sc", "structure")):
                missing.append(r["input_dir"])
                continue
            p, m = [np.array(json.loads(r[a])) for a in ("trans_conv2prim", "trans_conv2sc")]
            # Source transforms act on lattice columns. OffPath uses rows.
            raw = np.linalg.solve(p, m).T
            s = np.rint(raw).astype(int)
            if np.max(abs(raw - s)) > 1e-7:
                raise ValueError("nonintegral supercell")
            structure = json.loads(r["structure"])
            cell = np.array(structure["cell"])
            if abs(abs(np.linalg.det(cell)) / r["volume[A^3]"] - 1) > 1e-6:
                raise ValueError("volume mismatch")
            u = np.array(structure["positions"])
            if u.shape != (r["natoms_prim"], 3):
                raise ValueError("wrong number of basis sites")
            v = 2 * (u - u[0])
            defect = np.max(abs(v - v.round()))
            if int(r["natoms_sc"]) != r["natoms_sc"]:
                raise ValueError("noninteger atom count")
            rows.append(
                [
                    r["input_dir"],
                    r["mp_id"],
                    len(u),
                    int(r["natoms_sc"]),
                    " ".join(map(str, s.ravel())),
                    int(defect >= 1e-4),
                    " ".join(str(x) for a in structure["cell"] for x in a),
                ]
            )
    if sorted(missing) != ["mp-12240-2", "mp-12532-2", "mp-12954-2", "mp-13002"]:
        raise ValueError("unexpected exclusions")
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(FIELDS)
    w.writerows(sorted(rows))
    return out.getvalue().encode()


@cache
def classify(matrix):
    s = np.fromstring(matrix, dtype=int, sep=" ").reshape(3, 3)
    grid = SourceGrid(s)
    parity = grid.parity()
    # Independent parity count in the 2-torsion subgroup of the torus.
    fixed = sum(all(x % 2 == 0 for x in s @ v) for v in product(range(2), repeat=3))
    if parity["self_inverse_points"] != fixed:
        raise ArithmeticError("dual-grid and mod-two counts disagree")
    return grid.index, parity["odd_channel_blind"]


def audit(body):
    ids = defaultdict(set)
    raw_ids = set()
    keys = set()
    counts = Counter()
    indices = Counter()
    redesign = Counter()
    plans = io.StringIO()
    w = csv.writer(plans, lineterminator="\n")
    w.writerow(["input_dir", "index", "old_A", "new_A", "comparison", "pairs", "matrix_rows"])
    for r in csv.DictReader(io.StringIO(body.decode())):
        key = r["input_dir"]
        if key in keys:
            raise ValueError("duplicate input")
        keys.add(key)
        index, blind = classify(r["matrix_rows"])
        if index * int(r["atoms_primitive"]) != int(r["atoms_supercell"]):
            raise ValueError(f"atom count mismatch for {key}")
        raw_ids.add(r["mp_id"])
        # Nine raw mp_id strings include the calculation variant suffix.
        base = r["mp_id"].split("-")[1]
        if not base.isdigit() or base != key.split("-")[1]:
            raise ValueError(f"inconsistent ID for {key}")
        ids[base].add(blind)
        site_test = bool(int(r["nonhalf_site_pair"]))
        counts[blind, site_test] += 1
        if blind:
            indices[index] += 1
            if index >= 3:
                cell = np.fromstring(r["primitive_rows_angstrom"], sep=" ").reshape(3, 3)
                s = np.fromstring(r["matrix_rows"], dtype=int, sep=" ").reshape(3, 3)
                plan = design_cell(cell, s)
                redesign[index, plan["comparison"]] += 1
                w.writerow(
                    [
                        key,
                        index,
                        format(plan["source_distance_angstrom"], ".8f"),
                        format(plan["distance_angstrom"], ".8f"),
                        plan["comparison"],
                        plan["opposite_pairs"],
                        " ".join(str(x) for row in plan["matrix"] for x in row),
                    ]
                )
    return plans.getvalue().encode(), {
        "records": len(keys),
        "all_self_inverse": sum(indices.values()),
        "all_self_inverse_by_index": {str(k): indices[k] for k in sorted(indices)},
        "all_self_inverse_with_nonhalf_site_difference": counts[True, True],
        "same_index_designs": {
            str(k): {label: redesign[k, label] for label in ("longer", "equal", "shorter")}
            for k in (4, 8)
        },
        "unique_raw_mp_id_strings": len(raw_ids),
        "unique_mp_ids": len(ids),
        "mp_ids_only_self_inverse": sum(v == {True} for v in ids.values()),
        "mp_ids_with_both_statuses": sum(len(v) == 2 for v in ids.values()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="also check the 477 original Parquet shards")
    parser.add_argument(
        "--download", action="store_true", help="fetch missing shards into --cache"
    )
    parser.add_argument(
        "--write", action="store_true", help="regenerate the derived data from --cache"
    )
    args = parser.parse_args()
    if (args.download or args.write) and not args.cache:
        parser.error("--download and --write require --cache")
    if args.cache:
        projection = rebuild(args.cache, args.download)
        if args.write:
            TABLE.write_bytes(gzip.compress(projection, mtime=0))
        elif projection != gzip.decompress(TABLE.read_bytes()):
            raise ArithmeticError("metadata projection changed")
    designs, counts = audit(gzip.decompress(TABLE.read_bytes()))
    output = DATA / "designs.csv.gz"
    if args.write:
        output.write_bytes(gzip.compress(designs, mtime=0))
    if gzip.decompress(output.read_bytes()) != designs:
        raise ArithmeticError("designs changed")
    result = json.dumps(counts, indent=2) + "\n"
    dest = DATA / "counts.json"
    if args.write:
        dest.write_text(result)
    if dest.read_text() != result:
        raise ArithmeticError("count mismatch")
    print(result, end="")
