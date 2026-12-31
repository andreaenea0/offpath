"""Rebuild the convenience sample from content-checked PhononDB records."""

import argparse
import csv
import hashlib
import io
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import phonopy
import seekpath

ROOT = Path(__file__).resolve().parents[1]
FIELDS = [
    "mp_id",
    "atoms",
    "nac",
    "points_path",
    "path_thz",
    "grid_thz",
    "h",
    "k",
    "l",
    "path_nac_thz",
    "grid_nac_thz",
]


def fetch(row, folder):
    target = folder / (row["mp_id"] + ".yaml.xz")
    if target.exists():
        body = target.read_bytes()
    else:
        url = "https://mdr.nims.go.jp/download_all/" + row["mdr"] + ".zip"
        with urlopen(url, timeout=90) as r, ZipFile(io.BytesIO(r.read())) as archive:
            body = archive.read("phonopy_params.yaml.xz")
    if hashlib.sha256(body).hexdigest() != row["sha256"]:
        raise ValueError(f"source mismatch for {row['mp_id']}")
    if not target.exists():
        target.write_bytes(body)
    return target


def screen(task):
    row, folder = task
    f = fetch(row, folder)
    ph = phonopy.load(f, is_nac=True, fc_calculator="traditional", symmetrize_fc=True)
    s = ph.primitive
    nac = ph.nac_params is not None
    result = [row["mp_id"], len(s), int(nac)]
    if len(s) > 24:
        return result + [""] * (len(FIELDS) - len(result))
    d = seekpath.get_path_orig_cell((s.cell, s.scaled_positions, s.numbers))
    path = np.concatenate(
        [np.linspace(d["point_coords"][a], d["point_coords"][b], 101) for a, b in d["path"]]
    )
    grid = np.indices((8, 8, 8)).reshape(3, -1).T / 8
    q = np.concatenate([path, grid])

    def sample():
        ph.run_qpoints(q.copy())
        values = ph.qpoints.frequencies[:, 0]
        if not np.all(np.isfinite(values)):
            raise ValueError(f"invalid frequencies in {f}")
        j = np.argmin(values[len(path) :])
        return [f"{min(values[: len(path)]):.8f}", f"{values[len(path) + j]:.8f}"], grid[j]

    corrected = ["", ""]
    if nac:
        corrected, _ = sample()
        ph.nac_params = None
    mins, witness = sample()
    return result + [len(path), *mins, *witness, *corrected]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("out/cache"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--output", type=Path, default=Path("out/screen.csv"))
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with (ROOT / "data/sources.csv").open() as f:
        tasks = [(row, args.cache) for row in csv.DictReader(f)]
    with ProcessPoolExecutor(args.workers) as pool, args.output.open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(FIELDS)
        for row in pool.map(screen, tasks):
            writer.writerow(row)
            out.flush()
