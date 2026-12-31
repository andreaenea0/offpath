"""Independent finite-displacement test of one Fourier channel on mp-2951."""

import argparse
import hashlib
import subprocess
from functools import cache
from pathlib import Path

import numpy as np

from offpath import from_phonopy
from offpath import load_phonopy as _load_phonopy
from offpath.cell import _shorten, kernel

load_phonopy = cache(_load_phonopy)
ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/examples/2951.yaml.xz"
SITE = 8
Q = (1, 1, 1)
VALENCE = {"O": 6, "Ge": 4, "Cd": 12}


def deck(axis, step, cutoff, m=Q, n=3, *, source=SOURCE, site=SITE, valence=VALENCE, grid=None):
    """Move one atom. Keep the cosets in their original order."""
    primitive = load_phonopy(source).primitive
    if grid is None:
        h, reps = kernel(m, n)
        h = _shorten(h, primitive.cell)
    else:
        h, reps, n = grid.matrix, grid.representatives, grid.index
    lattice = h @ primitive.cell
    coords = (reps[:, None, :] + primitive.scaled_positions).reshape(-1, 3)
    xyz = ((coords @ np.linalg.inv(h)) % 1) @ lattice
    if np.ndim(axis):
        xyz[site] += np.asarray(axis) * (step / np.linalg.norm(axis))
    else:
        xyz[site, axis] += step

    def vector(v):
        return " ".join(f"{z:.14f}" for z in v)

    cell = "\n".join(f"      {label} {vector(v)}" for label, v in zip("ABC", lattice))
    sites = "\n".join(f"      {s} {vector(v)}" for s, v in zip(primitive.symbols * n, xyz))
    kinds = "\n".join(
        f"""    &KIND {s}
      BASIS_SET DZVP-MOLOPT-SR-GTH-q{n}
      POTENTIAL GTH-PBE-q{n}
    &END KIND"""
        for s, n in valence.items()
    )
    return f"""&GLOBAL
  PROJECT probe
  RUN_TYPE ENERGY_FORCE
  PRINT_LEVEL MEDIUM
&END GLOBAL
&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF {cutoff}
      REL_CUTOFF 40
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-10
    &END QS
    &SCF
      SCF_GUESS RESTART
      MAX_SCF 100
      EPS_SCF 1.0E-8
      &DIAGONALIZATION
        ALGORITHM STANDARD
      &END DIAGONALIZATION
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.4
        NBROYDEN 8
      &END MIXING
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
{cell}
    &END CELL
    &COORD
{sites}
    &END COORD
{kinds}
  &END SUBSYS
  &PRINT
    &FORCES ON
      NDIGITS 14
      FILENAME =forces.dat
    &END FORCES
  &END PRINT
&END FORCE_EVAL
"""


ARCHIVE = ROOT / "data/cp2k"
SETS = [(400, 10, 2), (600, 10, 3), (600, 5, 2), (900, 10, 3)]
HA_BOHR = 51.4220675  # eV / Angstrom


def cases():
    for cutoff, step, axes in SETS:
        for axis in range(axes):
            for sign in [1, -1]:
                key = f"{cutoff}_{axis}_{sign * step}"
                yield key, axis, step * sign, cutoff


def parse(record, atoms=60):
    """Reject partial, reordered or concatenated runs."""
    if (
        "SCF run NOT" in record
        or record.count("SCF run converged in") != 1
        or record.count("PROGRAM ENDED AT") != 1
        or record.count("ENERGY| Total FORCE_EVAL") != 1
        or record.count("Atomic forces [hartree/bohr]") != 1
    ):
        raise ValueError("need a single completed and converged force calculation")
    rows = [line.split() for line in record.splitlines() if line.startswith(" FORCES|")]
    data = [v for v in rows if len(v) > 1 and v[1].isdigit()]
    if [int(v[1]) for v in data] != list(range(1, atoms + 1)) or any(len(v) != 6 for v in data):
        raise ValueError(f"expected {atoms} forces in coset order")
    values = np.asarray([v[2:] for v in data], dtype=float)
    if not np.isfinite(values).all() or not np.allclose(
        np.linalg.norm(values[:, :3], axis=1), values[:, 3], rtol=1e-10, atol=1e-14
    ):
        raise ValueError("invalid force norm")
    return values[:, :3]


def channel(plus, minus, step, m=Q, n=3):
    """Return one Hessian column in eV/Å² and its local complex projection.

    Source at zero, target at R. The force derivative probes C(-R).
    """
    raw = -(plus - minus) * HA_BOHR / (2 * step)
    _, reps = kernel(m, n)
    phases = np.exp(-2j * np.pi * (reps @ m) / n)
    return raw, phases @ raw[SITE::20]


def replay(folder):
    ph = load_phonopy(SOURCE)
    if ph.primitive.symbols[SITE] != "O" or len(ph.primitive) != 20:
        raise ValueError("unexpected primitive structure")
    sl = slice(3 * SITE, 3 * SITE + 3)
    reference = from_phonopy(ph)
    local_blocks = reference.c[:, sl, sl]
    if not np.allclose(local_blocks, local_blocks.transpose(0, 2, 1), rtol=0, atol=1e-12):
        raise ValueError("archive no longer has symmetric same-site blocks")
    print("Archived site block", reference.matrices(np.array(Q) / 3)[sl, sl])
    scale = ph.unit_conversion_factor**2 / ph.primitive.masses[SITE]
    tables = []
    for cutoff, step, axes in SETS:
        columns = []
        defects = []
        for axis in range(axes):
            plus, minus = [
                parse((folder / f"{cutoff}_{axis}_{sign * step}.txt").read_text())
                for sign in [1, -1]
            ]
            raw, local = channel(plus, minus, step / 1000)
            columns.append(local * scale)
            defects.append(np.linalg.norm(raw.sum(axis=0)) / np.linalg.norm(raw))
        table = np.array(columns).T
        tables.append(table)
        print(f"{cutoff} Ry, {step / 1000:g} A, rows = response, columns = displacement")
        print(np.round(table, 6))
        print("relative summed force derivative by column", np.round(defects, 6))
        if axes == 3:
            print("Im D_zy, -Im D_yz", table[2, 1].imag, -table[1, 2].imag)
            print(
                "relative Hermiticity defect",
                np.linalg.norm(table - table.conj().T) / np.linalg.norm(table),
            )
    return tables


def extract(path, key, axis, step, cutoff, m=Q, n=3):
    """Save just the input digest, version, SCF trace, energy and raw force table."""
    folder = path / f"d{axis}_{10 if step > 0 else -10}"
    inp = (folder / f"{key}.inp").read_bytes()
    if inp != deck(axis, step / 1000, cutoff, m, n).encode():
        raise ValueError(f"{key}: different input")
    log = (folder / f"{key}.out").read_text()
    raw = (folder / f"{key}.dat").read_text()
    lines = [
        line.rstrip()
        for line in log.splitlines()
        if any(
            tag in line
            for tag in (
                "CP2K| version string:",
                "NoMix/Diag.",
                "Broy./Diag.",
                "SCF run",
                "ENERGY| Total FORCE_EVAL",
                "PROGRAM ENDED AT",
            )
        )
    ]
    text = (
        f"Input SHA256 {hashlib.sha256(inp).hexdigest()}\n"
        + "\n".join(lines)
        + "\n"
        + raw.strip("\n")
        + "\n"
    )
    parse(text, atoms=20 * n)
    return text


def run_jobs(folder, executable):
    """Run sequentially in a fresh directory, reusing local wavefunctions."""
    for key, axis, step, cutoff in cases():
        work = folder / f"d{axis}_{10 if step > 0 else -10}"
        with (work / f"{key}.out").open("x") as log:
            subprocess.run([executable, "-i", f"{key}.inp"], cwd=work, stdout=log, check=True)
        (work / "forces.dat").rename(work / f"{key}.dat")
        result = extract(folder, key, axis, step, cutoff)
        (folder / f"{key}.txt").write_text(result)
    replay(folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inputs", type=Path, help="write fresh CP2K jobs to a new directory")
    mode.add_argument("--extract", type=Path, help="import finished runs into data/cp2k")
    mode.add_argument(
        "--replay", type=Path, default=ARCHIVE, help="directory of force transcripts"
    )
    parser.add_argument(
        "--run", metavar="EXECUTABLE", help="also run new --inputs jobs sequentially"
    )
    args = parser.parse_args()
    if args.run and not args.inputs:
        parser.error("--run requires --inputs NEW_DIRECTORY")
    if args.inputs:
        args.inputs.mkdir(parents=True)
        for key, axis, step, cutoff in cases():
            folder = args.inputs / f"d{axis}_{10 if step > 0 else -10}"
            folder.mkdir(exist_ok=True)
            (folder / f"{key}.inp").write_text(deck(axis, step / 1000, cutoff))
        if args.run:
            run_jobs(args.inputs, args.run)
        return
    if args.extract:
        batch = {
            key: extract(args.extract, key, axis, step, cutoff)
            for key, axis, step, cutoff in cases()
        }
        ARCHIVE.mkdir(exist_ok=True)
        for key, text in batch.items():
            (ARCHIVE / f"{key}.txt").write_text(text)
    replay(args.replay)


if __name__ == "__main__":
    main()
