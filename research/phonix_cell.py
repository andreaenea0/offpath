"""Check the metadata against the archived ALAMODE supercell and Hessian."""

import csv
import gzip
import hashlib
import io
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from offpath.aliasing import SourceGrid
from offpath.design import design_cell

DATA = Path(__file__).resolve().parents[1] / "data/phonix"
SHA = "3297f8eff5cf638eb4f54ed703555bacb47d8b549819efe5a782231e1d8bedc1"


def check():
    with gzip.open(DATA / "cells.csv.gz", "rt") as f:
        (row,) = [r for r in csv.DictReader(f) if r["input_dir"] == "mp-2951"]
    cell = np.fromstring(row["primitive_rows_angstrom"], sep=" ").reshape(3, 3)
    s = np.fromstring(row["matrix_rows"], dtype=int, sep=" ").reshape(3, 3)
    raw = gzip.decompress((DATA / "mp-2951.xml.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected ALAMODE file")
    root = ET.parse(io.BytesIO(raw))
    basis = np.array(
        [np.fromstring(e.text, sep=" ") for e in root.findall("Structure/LatticeVector/*")]
    )
    np.testing.assert_allclose(s @ cell, 0.529177210903 * basis, rtol=0, atol=1e-8)
    mapping = np.zeros((4, 20), dtype=int)
    for e in root.findall("Symmetry/Translations/map"):
        mapping[int(e.get("tran")) - 1, int(e.get("atom")) - 1] = int(e.text)
    np.testing.assert_array_equal(np.sort(mapping.ravel()), np.arange(1, 81))
    mapping -= 1
    positions = np.full((80, 3), np.nan)
    for e in root.findall("Structure/Position/pos"):
        positions[int(e.get("index")) - 1] = np.fromstring(e.text, sep=" ")
    shifts = positions[mapping] - positions[mapping[0]]
    np.testing.assert_allclose(
        2 * shifts, np.rint(2 * shifts), rtol=0, atol=1e-8, equal_nan=False
    )
    translations = np.rint(2 * shifts).astype(int) % 2
    if (
        len(np.unique(translations[:, 0], axis=0)) != 4
        or (translations != translations[:, :1]).any()
    ):
        raise ValueError("incorrect translation classes")

    # Sum all cell images, retaining each unsymmetrised Cartesian entry.
    fc = np.zeros((20, 80, 3, 3))
    entries = root.findall("ForceConstants/HARMONIC/FC2")
    if len(entries) != 15768:
        raise ValueError("unexpected count of harmonic terms")
    for e in entries:
        i, a = map(int, e.get("pair1").split())
        j, b, _image = map(int, e.get("pair2").split())
        fc[i - 1, j - 1, a - 1, b - 1] += float(e.text)
    blocks = fc[np.arange(20), mapping]
    np.testing.assert_allclose(fc.sum(axis=1), 0, atol=1e-13)
    for images in mapping:
        part = fc[:, images]
        np.testing.assert_allclose(part, part.transpose(1, 0, 3, 2), rtol=0, atol=1e-13)
    print("Maximum same-site entry", np.max(abs(blocks)))
    print("Maximum same-site transpose residual", np.max(abs(blocks - blocks.swapaxes(-1, -2))))
    print("Source grid", SourceGrid(s).points)
    print("Best separation", design_cell(cell, s))
    print("With quarter-layer measurement", design_cell(cell, s, require=((2, 2, 1), 4)))


if __name__ == "__main__":
    check()
