"""Create, run or replay CP2K measurements with matched primitive k meshes."""

import argparse
import hashlib
import subprocess
from functools import cache
from pathlib import Path

import numpy as np
from probe import ARCHIVE, HA_BOHR, ROOT, SITE, SOURCE, VALENCE, Q, deck, load_phonopy, parse

from offpath.aliasing import SourceGrid, source_matrix
from offpath.cell import _shorten, kernel
from offpath.diamond import DUAL, DiamondPlan
from offpath.quadrature import common_mesh

SILICON = ROOT / "data/examples/149.yaml.xz"
STORE = ARCHIVE / "matched"
# Source file, displaced site, q, supercell index, axes in calculation order.
CASES = {
    "path864": (SILICON, 0, (6, 5, 3), 12, (0, 1, 2)),
    "mirror864": (SILICON, 0, (1, 2, 4), 6, (0, 1, 2)),
    "mirror256": (SILICON, 0, (5, 4, 3), 8, (0, 1, 2)),
    "siw": (SILICON, 0, (1, 2, -1), 4, (2, 0)),
    "sia": (SILICON, 0, (0, 1, -1), 4, (2,)),
    "siw256": (SILICON, 0, (1, 2, -1), 4, (2,)),
    "sia256": (SILICON, 0, (0, 1, -1), 4, (2,)),
    "third": (SILICON, 0, None, 36, ("mix",)),
    "checka": (SILICON, 0, (1, 2, 1), 3, (0, 1, 2)),
    "checkb": (SILICON, 1, (1, 2, 1), 3, (0, 1, 2)),
    "full": (SILICON, 0, None, 32, (2,)),
    "diamond": (SILICON, 0, None, 16, (111,)),
    "diamond256": (SILICON, 0, None, 16, (111,)),
    "diamond864": (SILICON, 0, None, 16, (111,)),
    "cd3": (SOURCE, SITE, Q, 3, (1, 2, 0)),
    "cd4": (SOURCE, SITE, (2, 2, 1), 4, (1, 2, 0)),
}


@cache
def cell(name):
    src, _, m, n, _ = CASES[name]
    if name == "full":
        return source_matrix(load_phonopy(SILICON))
    if m is None:
        return DiamondPlan(3 if name == "third" else 2).sample.matrix
    return _shorten(kernel(m, n)[0], load_phonopy(src).primitive.cell)


@cache
def electronic(name):
    if name in ("third", "checka", "checkb"):
        mesh = common_mesh(3 * DUAL)
    elif CASES[name][0] == SILICON:
        factor = 3 if name.endswith("864") else 2 if name.endswith("256") else 1
        mesh = common_mesh(factor * source_matrix(load_phonopy(SILICON)))
    else:
        mesh = common_mesh(cell("cd3"), cell("cd4"))
    return mesh.fold(cell(name), time_reversal=True)


def jobs(name):
    for axis in CASES[name][-1]:
        for step in (10, -10):
            yield f"{axis}_{step}", axis, step


def job_input(name, axis, step):
    source, site, m, n, _ = CASES[name]
    si = source == SILICON
    template = deck(
        {111: (1, 1, 1), "mix": (np.sqrt(2), 0, 1)}.get(axis, axis),
        step / 1000,
        900,
        m,
        n,
        source=source,
        grid=SourceGrid(cell(name)) if m is None else None,
        site=site,
        valence={"Si": 4} if si else VALENCE,
    )
    if name in ("cd4", "third"):
        template = template.replace("NBROYDEN 8", "NBROYDEN 3")
    k = electronic(name)
    lines = ["    &KPOINTS", "      SCHEME GENERAL", "      UNITS B_VECTOR", "      VERBOSE T"]
    for point, w in zip(k.points, k.weights, strict=True):
        if si:
            xyz = " ".join(str(float(x)) for x in point)
        else:
            xyz = " ".join(
                "0" if x == 0 else str(float(x if x <= 0.5 else x - 1)) for x in point
            )
        lines.append(f"      KPOINT {xyz} {w / sum(k.weights)}")
    lines.extend(["    &END KPOINTS", "    &MGRID"])
    return template.replace("    &MGRID", "\n".join(lines))


def transcript(folder, key, expected):
    if (folder / f"{key}.inp").read_bytes() != expected.encode():
        raise ValueError(f"{key} input differs")
    output = (folder / f"{key}.out").read_text().splitlines()
    tags = (
        "CP2K| version string:",
        "BRILLOUIN|",
        "NoMix/Diag.",
        "Broy./Diag.",
        "SCF run",
        "ENERGY| Total FORCE_EVAL",
        "PROGRAM ENDED AT",
    )
    trace = [line.rstrip() for line in output if any(t in line for t in tags)]
    raw = (folder / f"{key}.dat").read_text().strip("\n")
    return "\n".join(
        [f"Input SHA256 {hashlib.sha256(expected.encode()).hexdigest()}", *trace, raw, ""]
    )


def verify(record, expected, atoms):
    if (
        record.splitlines()[0]
        != f"Input SHA256 {hashlib.sha256(expected.encode()).hexdigest()}"
    ):
        raise ValueError("input digest mismatch")
    rows = [line.split() for line in record.splitlines() if line.startswith(" BRILLOUIN|")]
    observed = np.array([v[2:] for v in rows if len(v) == 6 and v[1].isdigit()], dtype=float)
    points = np.array(
        [
            line.split()[1:]
            for line in expected.splitlines()
            if line.lstrip().startswith("KPOINT ")
        ],
        dtype=float,
    )
    np.testing.assert_allclose(observed, points[:, [3, 0, 1, 2]], atol=5.1e-6, rtol=0)
    return parse(record, atoms=atoms)


def readout(name, folder=STORE, *, multiple=1):
    """Read the measured column, optionally at another character of the cyclic cell."""
    src, site, m, n, axes = CASES[name]
    if not isinstance(multiple, int) or (m is None and multiple != 1):
        raise ValueError("use an integer multiple for a cyclic cell")
    ph = load_phonopy(src)
    forces = {}
    for key, axis, step in jobs(name):
        record = (folder / name / f"{key}.txt").read_text()
        forces[axis, step] = verify(record, job_input(name, axis, step), n * len(ph.primitive))
    if m is None:
        grid = SourceGrid(cell(name))
        phase = np.exp(-2j * np.pi * (grid.points @ grid.representatives.T))
    else:
        _, reps = kernel(m, n)
        phase = np.exp(-2j * np.pi * multiple * (reps @ m) / n)
    mass = np.array(ph.primitive.masses)
    scale = ph.unit_conversion_factor**2 / np.sqrt(mass * mass[site])
    derivatives = {}
    for axis in axes:
        raw = -(forces[axis, 10] - forces[axis, -10]) * HA_BOHR / 0.020
        block = (phase @ raw.reshape(n, -1)).reshape(*phase.shape[:-1], len(mass), 3) * scale[
            :, None
        ]
        defect = np.linalg.norm(raw.sum(0)) / np.linalg.norm(raw)
        derivatives[axis] = (block, float(defect))
    return derivatives


def process(args, name):
    if args.inputs or args.extract:
        work = (args.inputs or args.extract) / name
        if args.inputs:
            work.mkdir(parents=True)
        for key, axis, step in jobs(name):
            body = job_input(name, axis, step)
            if args.inputs:
                (work / f"{key}.inp").write_text(body)
                if not args.run:
                    continue
                with (work / f"{key}.out").open("x") as log:
                    subprocess.run(
                        [args.run, "-i", f"{key}.inp"], cwd=work, stdout=log, check=True
                    )
                (work / "forces.dat").rename(work / f"{key}.dat")
            record = transcript(work, key, body)
            verify(record, body, CASES[name][3] * (2 if CASES[name][0] == SILICON else 20))
            dest = STORE / name if args.extract else work
            dest.mkdir(exist_ok=True, parents=True)
            (dest / f"{key}.txt").write_text(record)
        if args.inputs and not args.run:
            return
    print(name, electronic(name))
    for axis, (block, defect) in readout(name, args.inputs or STORE).items():
        print(
            axis,
            block[CASES[name][1]] if block.ndim == 2 else block.shape,
            "sum defect",
            defect,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inputs", type=Path)
    mode.add_argument("--extract", type=Path)
    parser.add_argument("--run", metavar="EXECUTABLE")
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    args = parser.parse_args()
    if args.run and not args.inputs:
        parser.error("--run requires --inputs NEW_DIRECTORY")
    for name in args.cases:
        process(args, name)
