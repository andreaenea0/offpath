"""Archive and decode two-site carbon DFPT calculations from Quantum ESPRESSO."""

import argparse
import hashlib
import json
import lzma
import re
from itertools import product
from pathlib import Path

import numpy as np

from offpath import Model
from offpath.diamond import FCC

DATA = Path(__file__).resolve().parents[1] / "data/carbon"
PSEUDOS = {
    "C.pbe-n-kjpaw_psl.0.1.UPF": "edee02c289adea864d21a70d9fa3d40db3d477348030456f5e86ff1ef7aa2aef",
    "C.pbe-mt_gipaw.UPF": "a30eca0fbeec806e3015e87dd58d945146f7e10b3337380053d9bf4089e71504",
    "C.UPF": "9c06aa642d22981491b32a18ec129086fe8366164984930389e4fc071c978639",
}
RY_BOHR2 = 13.605693 / 0.529177210903**2
SCALE = RY_BOHR2 * 15.6333023**2 / 12
CASES = (
    "pbe_10",
    "lda_10",
    "gp",
    "gl",
    "gp6",
    "gp8",
    "q4",
    "f6",
    "fx",
    "fy",
    "fz",
    "gx",
    "gy",
    "gz",
    "hx",
    "hw",
    "hy",
    "hz",
    "tp",
    "tl",
    "pai",
    "paj",
    "pak",
    "pal",
    "ncj",
    "nck",
    "ncl",
    "pci",
    "pcj",
    "pck",
    "pcl",
)


def read(case):
    with lzma.open(DATA / f"{case}.json.xz", "rt") as f:
        return json.load(f)


def archive(folder, case):
    p = folder / case
    decks = [p / "scf.in"]
    if case in ("gp", "gl", "gp6", "gp8"):
        decks.append(p / "grid.in")
    elif not case.endswith("_10"):
        decks += sorted(u for u in p.glob("*.in") if u.stem != "scf")
    pp = next(k for k in PSEUDOS if k in decks[0].read_text())
    if hashlib.sha256((p / pp).read_bytes()).hexdigest() != PSEUDOS[pp]:
        raise ValueError(f"{case} pseudopotential mismatch")
    bundle = {}
    for deck in decks:
        log = deck.with_suffix(".out").read_text()
        # For the original PAW series preserve the intermediate Davidson
        # warnings. Require clean final iterations and a separate CG replay.
        checked = log.lower()
        if case in {"pai", "paj", "pak", "pal"} and deck.stem == "scf":
            if len(
                re.findall(
                    r"^ +c_bands: +[0-9]+ eigenvalues not converged", checked, re.MULTILINE
                )
            ) != checked.count("eigenvalues not converged"):
                raise ValueError(f"unrecognised Davidson warning in {deck}")
            later = checked.rsplit("eigenvalues not converged", 1)[-1]
            if later.count("iteration #") >= 5:
                checked = checked.replace("eigenvalues not converged", "")
        if (
            "JOB DONE." not in log
            or "convergence has been achieved" not in log.lower()
            or "not converged" in checked
            or "convergence not achieved" in log.lower()
        ):
            raise ValueError(f"incomplete {deck}")
        bundle[deck.name] = deck.read_text()
        bundle[deck.stem + ".excerpt"] = "\n".join(
            s
            for s in log.splitlines()
            if re.search(
                r"Program (?:PWSCF|PHONON)|eigenvalues not converged|convergence has|convergence threshold|total\s+stress|^!|JOB DONE|Calculation of q|^\s+q\s+=|^\s+freq \(",
                s,
                re.IGNORECASE,
            )
        )
        if deck.stem == "scf":
            continue
        files = list(p.glob("m.dyn*")) if deck.stem == "grid" else [deck.with_suffix(".dyn")]
        for f in files:
            bundle[f.name] = f.read_text()
    DATA.mkdir(exist_ok=True, parents=True)
    with lzma.open(DATA / f"{case}.json.xz", "wt") as f:
        json.dump(bundle, f, sort_keys=True, indent=2)


def blocks(text):
    """Read each member of a q star once, omitting the final eigensystem."""
    for part in text.split("Dynamical  Matrix in cartesian axes")[1:]:
        lines = part.strip().splitlines()
        t = np.array(lines[0].split()[3:6], float)
        d = np.zeros((6, 6), complex)
        for k, (i, j) in enumerate(product(range(2), repeat=2)):
            at = 2 + 4 * k
            if list(map(int, lines[at].split())) != [i + 1, j + 1]:
                raise ValueError("unexpected atom order")
            x = np.array([row.split() for row in lines[at + 1 : at + 4]], float)
            d[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = x[:, ::2] + 1j * x[:, 1::2]
        np.testing.assert_allclose(d, d.conj().T, atol=1e-10, rtol=0)
        yield t, d * SCALE


def direct(bundle, key):
    t, d = next(blocks(bundle[key + ".dyn"]))
    target = np.fromstring(bundle[key + ".in"].strip().splitlines()[-1], sep=" ")
    np.testing.assert_allclose(t, target, atol=1e-9, rtol=0)
    freq = re.findall(r"freq\s*\(\s*\d+\)\s*=\s*([-.0-9]+)\s*\[THz\]", bundle[key + ".dyn"])
    np.testing.assert_allclose(
        np.sqrt(np.linalg.eigvalsh(d)), np.array(freq, float), atol=2e-5, rtol=0
    )
    return t, d


def mesh(case):
    bundle = read(case)
    n = int(re.search(r"nq1=(\d+)", bundle["grid.in"])[1])
    grid = np.empty((n, n, n, 6, 6), complex)
    seen = set()
    for name, text in bundle.items():
        if not re.fullmatch(r"m\.dyn[1-9]\d*", name):
            continue
        for t, d in blocks(text):
            q = t @ FCC / 2
            np.testing.assert_allclose(q * n, np.rint(q * n), atol=1e-7, rtol=0)
            r = tuple(np.rint(q * n).astype(int) % n)
            if r in seen:
                raise ValueError("duplicate wavevector")
            seen.add(r)
            grid[r] = d
    if len(seen) != n**3:
        raise ValueError("incomplete phonon mesh")
    return interpolate(grid)


def interpolate(grid):
    """Split every periodised pair equally among its nearest Cartesian images."""
    n = len(grid)
    c = np.fft.fftn(grid, axes=(0, 1, 2)) / n**3
    np.testing.assert_allclose(c.imag, 0, atol=1e-10)
    terms = {}
    shifts = n * np.array(list(product(range(-2, 3), repeat=3)))
    for r in np.ndindex(n, n, n):
        p = r + shifts
        for i, j in product(range(2), repeat=2):
            distance = np.sum((2 * p @ FCC + j - i) ** 2, axis=1)
            ties = p[distance == distance.min()]
            sl = np.s_[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]
            for s in ties:
                terms.setdefault(tuple(s), np.zeros((6, 6)))[sl] = c.real[r][sl] / len(ties)
    pairs = [(d + terms[tuple(np.negative(k))].T) / 2 for k, d in terms.items()]
    model = Model(list(terms), pairs)
    q = np.array(list(np.ndindex(n, n, n))) / n
    np.testing.assert_allclose(model.matrices(q), grid.reshape(-1, 6, 6), atol=1e-9, rtol=0)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--unpack", type=Path, help="write decks, output excerpts and matrices")
    group.add_argument(
        "--pack", type=Path, help="rebuild archives from completed local QE jobs"
    )
    parser.add_argument("cases", nargs="*")
    args = parser.parse_args()
    for case in args.cases or CASES:
        if case not in CASES:
            raise ValueError(case)
        if args.pack:
            archive(args.pack, case)
        else:
            dest = args.unpack / case
            dest.mkdir(exist_ok=False, parents=True)
            for name, text in read(case).items():
                if Path(name).name != name:
                    raise ValueError("invalid filename")
                (dest / name).write_text(text)
