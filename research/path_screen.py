"""Compare every stored ALAMODE path and eigenvalue list in two Phonix shards."""

import argparse
import csv
import hashlib
import io
import re
import tarfile
from pathlib import Path

import numpy as np
from replication import DATA, SHARDS, subset

TABLE = DATA / "path-screen.csv"
FIELDS = ("id", "path_cm-1", "evec_cm-1", "points", "modes")


def records(folder, start):
    archive = folder / f"data_{start:07d}-{start + 999:07d}.tar.gz"
    with archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHARDS[start]:
            raise ValueError(f"source mismatch for {archive.name}")
    rows = subset(start)
    with tarfile.open(archive, mode="r|gz", bufsize=2**20) as tar:
        for item in tar:
            key = Path(item.name).name.removesuffix(".tar.gz")
            if not item.isfile() or not item.name.endswith(".tar.gz") or key not in rows:
                continue
            with tarfile.open(
                fileobj=io.BytesIO(tar.extractfile(item).read()), mode="r|gz", bufsize=2**17
            ) as sub:
                parts = {}
                for z in sub:
                    if (
                        z.isfile()
                        and "/harmonic/" in z.name
                        and z.name.endswith((".bands", ".evec"))
                    ):
                        parts[Path(z.name).suffix] = sub.extractfile(z).read()
                    if len(parts) == 2:
                        break
            bands = np.loadtxt(io.BytesIO(parts[".bands"]), ndmin=2)[:, 1:]
            ev = parts[".evec"]
            nq = len(re.findall(rb"^## kpoint [^:]+:", ev, re.MULTILINE))
            vals = np.array(
                re.findall(rb"^### mode +[0-9]+ : +([^\s]+)", ev, re.MULTILINE), float
            )
            n = 3 * int(rows[key]["atoms_primitive"])
            if bands.shape[1] != n or len(vals) != n * nq:
                raise ValueError(f"incomplete spectrum for {key}")
            x = vals.min()
            freq = np.sign(x) * np.sqrt(abs(x)) * 109737.3157
            yield [key, format(bands.min(), ".10g"), format(freq, ".10g"), str(nq), str(n)]


def check(rows):
    meta = subset(1) | subset(2001)
    if sorted(meta) != sorted(r[0] for r in rows):
        raise ValueError("coverage mismatch")
    for key, _, _, nq, n in rows:
        if int(nq) * int(n) != 3 * int(meta[key]["atoms_supercell"]):
            raise ValueError(f"unexpected grid size for {key}")
    a = np.array([r[1:3] for r in rows], float)
    assert np.isfinite(a).all()
    for cutoff in (-5, -10, -15, -20, -30):
        path, ev = (a < cutoff).T
        print(
            f"{cutoff:3d} cm^-1   neither {(~path & ~ev).sum()}   path only {(path & ~ev).sum()}   evec only {(ev & ~path).sum()}   both {(path & ev).sum()}"
        )
        if cutoff == -15:
            assert (~path).sum() == 265 and not (ev & ~path).any()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="recompute from two local Phonix archives")
    args = parser.parse_args()
    with TABLE.open() as f:
        header, *rows = csv.reader(f)
    assert tuple(header) == FIELDS
    check(rows)
    if args.sources:
        rebuilt = sorted(r for start in SHARDS for r in records(args.sources, start))
        if rebuilt != rows:
            raise ValueError("archive replay differs from saved table")
        print("All spectra match the summary.")
