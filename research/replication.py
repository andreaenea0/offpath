"""Rebuild or replay the preregistered two-shard same-site comparison."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from offpath.aliasing import SourceGrid
from offpath.axial import axial_report, axial_vectors

DATA = Path(__file__).resolve().parents[1] / "data/phonix"
SHARDS = {
    2001: "b7c3f4a31ec0483d9a9dc17664510be530356fe6ebfd3c636bb852f53d6760ac",
    1: "3addadbf55c1d70a82b1cb168530cb8bda26f3d493678720a26d181bb8c772b7",
}


def matrices(row):
    s = np.fromstring(row["matrix_rows"], dtype=int, sep=" ").reshape(3, 3)
    a = np.fromstring(row["primitive_rows_angstrom"], sep=" ").reshape(3, 3)
    return s, a


def subset(start):
    with gzip.open(DATA / "cells.csv.gz", "rt") as f:
        return {
            r["input_dir"]: r
            for r in csv.DictReader(f)
            if start <= int(r["input_dir"].split("-")[1]) < start + 1000
        }


def harmonic(raw, row):
    """Check ALAMODE atom maps and accumulate Cartesian blocks before projection."""
    s, a = matrices(row)
    xml = ET.fromstring(raw)
    n = int(xml.findtext("Symmetry/NumberOfTranslations"))
    atoms = int(xml.findtext("Structure/NumberOfAtoms"))
    count = int(row["atoms_primitive"])
    if n != SourceGrid(s).index or n * count != atoms or atoms != int(row["atoms_supercell"]):
        raise ValueError("metadata and XML counts differ")
    lattice = 0.529177210903 * np.array(
        [np.fromstring(e.text, sep=" ") for e in xml.findall("Structure/LatticeVector/*")]
    )
    # A Cartesian frame change preserves the row Gram matrix.
    target = s @ a
    gram = target @ target.T
    metric_error = np.linalg.norm(lattice @ lattice.T - gram) / np.linalg.norm(gram)
    if not metric_error < 1e-6:
        raise ValueError(f"relative cell metric error {metric_error}")
    mapping = np.zeros((n, count), dtype=int)
    for e in xml.findall("Symmetry/Translations/map"):
        mapping[int(e.get("tran")) - 1, int(e.get("atom")) - 1] = int(e.text)
    np.testing.assert_array_equal(np.sort(mapping.ravel()), np.arange(1, atoms + 1))
    mapping -= 1
    pos = np.full((atoms, 3), np.nan)
    names = np.full(atoms, "", dtype="U4")
    for e in xml.findall("Structure/Position/pos"):
        i = int(e.get("index")) - 1
        pos[i] = np.fromstring(e.text, sep=" ")
        names[i] = e.get("element")
    offsets = pos[mapping] - pos[mapping[0]]
    deviation = offsets - offsets[:, :1]
    np.testing.assert_allclose(
        deviation, np.rint(deviation), atol=1e-6, rtol=0, equal_nan=False
    )
    translations = offsets[:, 0] @ s
    np.testing.assert_allclose(
        translations, np.rint(translations), rtol=0, atol=1e-5, equal_nan=False
    )
    if (names[mapping] != names[mapping[0]]).any() or (names == "").any():
        raise ValueError("inconsistent element labels")
    fc = np.zeros((count, atoms, 3, 3))
    for e in xml.findall("ForceConstants/HARMONIC/FC2"):
        i, x = map(int, e.get("pair1").split())
        j, y, _ = map(int, e.get("pair2").split())
        fc[i - 1, j - 1, x - 1, y - 1] += float(e.text)
    if not np.isfinite(fc).all() or not np.any(fc):
        raise ValueError("empty or nonfinite force constants")
    return metric_error, names[mapping[0]], np.rint(translations).astype(int), fc[:, mapping]


def extract(raw, row):
    metric_error, symbols, shifts, fc = harmonic(raw, row)
    return {
        "xml_sha256": hashlib.sha256(raw).hexdigest(),
        "metric_error": float(f"{metric_error:.8g}"),
        "symbols": symbols.tolist(),
        "translations": shifts.tolist(),
        "blocks": fc[np.arange(len(symbols)), :, np.arange(len(symbols))]
        .swapaxes(0, 1)
        .tolist(),
    }


def rebuild(folder, start, rows):
    """Read only regular named members. No unpacking into the working tree."""
    archive = folder / f"data_{start:07d}-{start + 999:07d}.tar.gz"
    with archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHARDS[start]:
            raise ValueError(f"source mismatch for {archive.name}")
    records = {}
    unmatched = []
    with tarfile.open(archive, mode="r|gz", bufsize=2**20) as tar:
        for item in tar:
            if not item.isfile() or not item.name.endswith(".tar.gz"):
                continue
            key = Path(item.name).name.removesuffix(".tar.gz")
            if key not in rows:
                unmatched.append(key)
                continue
            if key in records:
                raise ValueError(f"duplicate member {key}")
            with tarfile.open(
                fileobj=io.BytesIO(tar.extractfile(item).read()), mode="r:gz"
            ) as src:
                raw = src.extractfile(f"{key}/force_constants/FC2.xml").read()
            try:
                records[key] = extract(raw, rows[key])
            except Exception as exc:
                raise ValueError(f"failed XML check for {key}") from exc
    if missing := set(rows) - set(records):
        raise ValueError(f"missing calculations {sorted(missing)}")
    return {"unmatched": sorted(unmatched), "records": records}


def evaluate(row, record):
    grid = SourceGrid(matrices(row)[0])
    count = int(row["atoms_primitive"])
    r = np.asarray(record["translations"], dtype=int)
    blocks = np.asarray(record["blocks"])
    if blocks.shape != (grid.index, count, 3, 3) or r.shape != (grid.index, 3):
        raise ValueError("inconsistent array shape")
    # Integer residue labels avoid relying on an ordering of translation maps.
    labels = (grid.numerators @ r.T) % grid.index
    ids = {tuple(col): i for i, col in enumerate(labels.T)}
    if len(ids) != grid.index:
        raise ValueError("duplicate translation class")
    inverse = [ids[tuple(-v % grid.index)] for v in labels.T]
    np.testing.assert_allclose(blocks, blocks[inverse].swapaxes(-1, -2), rtol=0, atol=1e-10)
    phase = np.exp(2j * np.pi * labels / grid.index)
    np.testing.assert_allclose(
        phase.conj().T @ phase / grid.index, np.eye(grid.index), atol=1e-12
    )
    fourier = np.einsum("qt,tiab->qiab", phase, blocks)
    vectors = axial_vectors(blocks)
    qvectors = axial_vectors(fourier.imag)
    np.testing.assert_allclose(
        np.einsum("tia,tib->iab", vectors, vectors),
        np.einsum("qia,qib->iab", qvectors, qvectors) / grid.index,
        rtol=1e-9,
        atol=1e-16,
    )
    pairs = grid.parity()["opposite_pairs"]
    for i, element in enumerate(record["symbols"]):
        result = axial_report(blocks[:, i])
        amp = result["skew_fraction"]
        err = result["one_axis_error"] or 0.0
        if (not pairs and amp > 1e-10) or (pairs == 1 and amp * err > 1e-10):
            raise ArithmeticError("parity control failed")
        yield (element, i, pairs, amp, err)


def analyse(rows, data):
    if set(rows) != set(data["records"]):
        raise ValueError("the joined cohort changed")
    observations = []
    for key in sorted(rows):
        for args in evaluate(rows[key], data["records"][key]):
            observations.append((key, *args))
    eligible = {key for key, _, _, pairs, _, _ in observations if pairs >= 2}

    def hits(a, e):
        return {
            key
            for key, _, _, pairs, amp, err in observations
            if pairs >= 2 and amp >= a and err >= e
        }

    def ids(keys):
        return {k.split("-")[1] for k in keys}

    success = hits(0.01, 0.2)
    summary = {
        "joined": len(rows),
        "tar_only": len(data["unmatched"]),
        "all_self_inverse": len({k for k, _, _, p, _, _ in observations if not p}),
        "one_pair": len({k for k, _, _, p, _, _ in observations if p == 1}),
        "eligible": len(eligible),
        "hits": len(success),
        "eligible_ids": len(ids(eligible)),
        "hit_ids": len(ids(success)),
        "sensitivity": [
            [len(hits(a, e)) for e in (0.1, 0.2, 0.4)] for a in (0.001, 0.01, 0.05)
        ],
    }
    return observations, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="verify against the two original tar files")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.cache:
        parser.error("--write requires --cache")
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        ["input_dir", "element", "site", "opposite_pairs", "skew_fraction", "one_axis_error"]
    )
    counts = {}
    for start in SHARDS:
        rows = subset(start)
        path = DATA / f"images-{start}.json.gz"
        if args.cache:
            proj = rebuild(args.cache, start, rows)
            if args.write:
                raw = json.dumps(
                    proj, sort_keys=True, separators=(",", ":"), allow_nan=False
                ).encode()
                path.write_bytes(gzip.compress(raw, mtime=0))
        data = json.loads(gzip.decompress(path.read_bytes()))
        if args.cache and data != proj:
            raise ArithmeticError(f"archive projection changed for {start}")
        sites, summary = analyse(rows, data)
        counts[str(start)] = summary
        print(start, summary, flush=True)
        for key, elem, i, pairs, amp, err in sites:
            w.writerow([key, elem, i, pairs, f"{amp:.8f}", f"{err:.8f}"])
    targets = {
        "replication.json": json.dumps(counts, indent=2) + "\n",
        "sites.csv": out.getvalue(),
    }
    for name, value in targets.items():
        if args.write:
            (DATA / name).write_text(value)
        if (DATA / name).read_text() != value:
            raise ArithmeticError(f"{name} changed")


if __name__ == "__main__":
    main()
