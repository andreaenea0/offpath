"""Replay the four-cell CP2K holdout against the frozen three-cell prediction."""

import argparse
import hashlib
import subprocess
from pathlib import Path

import numpy as np
from probe import ARCHIVE, HA_BOHR, SITE, SOURCE, channel, deck, extract, load_phonopy, parse

POINT = (2, 2, 1)
HOLDOUT = ARCHIVE / "quarter"


def jobs(cutoff):
    for axis in (1, 2) if cutoff == 600 else (1, 2, 0):
        for step in (10, -10):
            yield f"{cutoff}_{axis}_{step}", axis, step


def inputs(folder, executable):
    folder.mkdir(parents=True)
    for cutoff in (600, 900):
        for key, axis, step in jobs(cutoff):
            run_one(folder, executable, key, axis, step, cutoff)


def run_one(folder, executable, key, axis, step, cutoff):
    work = folder / f"d{axis}_{step}"
    work.mkdir(exist_ok=True)
    (work / f"{key}.inp").write_text(deck(axis, step / 1000, cutoff, POINT, 4))
    if executable:
        if axis == 0:
            # At 900 Ry start x from the converged y calculation of the same sign.
            wave = "probe-RESTART.wfn"
            (work / wave).write_bytes((folder / f"d1_{step}" / wave).read_bytes())
        with (work / f"{key}.out").open("x") as log:
            subprocess.run([executable, "-i", f"{key}.inp"], cwd=work, stdout=log, check=True)
        (work / "forces.dat").rename(work / f"{key}.dat")
        record = extract(folder, key, axis, step, cutoff, POINT, 4)
        (folder / f"{key}.txt").write_text(record)


def columns(folder, m, n, cutoff):
    ph = load_phonopy(SOURCE)
    scale = ph.unit_conversion_factor**2 / ph.primitive.masses[SITE]
    forces = {}
    for key, axis, step in jobs(cutoff):
        body = (folder / f"{key}.txt").read_text()
        inp = deck(axis, step / 1000, cutoff, m, n).encode()
        if body.splitlines()[0] != f"Input SHA256 {hashlib.sha256(inp).hexdigest()}":
            raise ValueError(f"{key} does not match the input")
        forces[axis, step] = parse(body, atoms=20 * n)
    response, defects = [], []
    for axis in (1, 2) if cutoff == 600 else (0, 1, 2):
        raw, local = channel(forces[axis, 10], forces[axis, -10], 0.010, m, n)
        response.append(local * scale)
        defects.append(np.linalg.norm(raw.sum(axis=0)) / np.linalg.norm(raw))
        # A spatially uniform correction cancels identically at both probes.
        uniform = raw.mean(axis=0) * (0.020 / HA_BOHR)
        _, shifted = channel(forces[axis, 10] + uniform, forces[axis, -10], 0.010, m, n)
        np.testing.assert_allclose(shifted, local, rtol=0, atol=1e-12)
        if n == 4:
            # Independent sign and order check for 1, -i, -1, i.
            check = raw[SITE + 60] - raw[SITE + 20]
            np.testing.assert_allclose(local.imag, check, rtol=0, atol=1e-12)
    return np.array(response).T, np.array(defects)


def measure(folder, m, n, cutoff):
    block, defect = columns(folder, m, n, cutoff)
    return np.array([block[2, -2].imag, -block[1, -1].imag]), defect[-2:]


def axial(block):
    # The imaginary part of the Hermitian projection is real skew.
    a = (block.imag - block.imag.T) / 2
    return a[[2, 0, 1], [1, 2, 0]]


def mismatch(u, v):
    """Minimum relative residuals for fixed ratio and free scalar profile."""
    ratio = 4 / (3 * np.sqrt(3))
    joint = np.stack((u, v))
    norm = np.linalg.norm(joint)
    constrained = np.linalg.norm(v - ratio * u) / (np.hypot(1, ratio) * norm)
    flexible = np.linalg.svd(joint, compute_uv=False)[1] / norm
    return constrained, flexible


def replay(folder=HOLDOUT, cutoff=600):
    print(f"Cutoff {cutoff} Ry")
    three, _ = measure(ARCHIVE, (1, 1, 1), 3, cutoff)
    predicted = three * 4 / (3 * np.sqrt(3))
    observed, defects = measure(folder, POINT, 4, cutoff)
    print("Columns: Im D_zy and -Im D_yz in THz^2")
    print("Three-cell input", three)
    print("Predicted", predicted)
    print("Observed", observed)
    print("Relative discrepancy (%)", 100 * (observed / predicted - 1))
    print("Observed difference", observed[0] - observed[1])
    print("Relative summed derivative (%) for y and z", 100 * defects)
    a, _ = columns(ARCHIVE, (1, 1, 1), 3, cutoff)
    b, err = columns(folder, POINT, 4, cutoff)
    print("Exploratory Im D_xy, Im D_xz")
    print("Extrapolated", a[0, -2:].imag * 4 / (3 * np.sqrt(3)))
    print("Observed", b[0, -2:].imag)
    if cutoff == 900:
        print("Opposite entries -Im D_yx, -Im D_zx", -b[1:, 0].imag)
        print("Summed derivative for x (%)", 100 * err[0])
        for block in (a, b):
            print("Raw Im D", block.imag)
            print(
                "Relative Hermiticity defect",
                np.linalg.norm(block - block.conj().T) / np.linalg.norm(block),
            )
        u, v = axial(a), axial(b)
        print("Axial vectors", u, v)
        print("Minimum fractional residual, fixed and free profile", mismatch(u, v))
    return observed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inputs", type=Path)
    mode.add_argument("--extract", type=Path)
    parser.add_argument("--run", metavar="EXECUTABLE")
    args = parser.parse_args()
    if args.run and not args.inputs:
        parser.error("--run requires --inputs NEW_DIRECTORY")
    if args.inputs:
        inputs(args.inputs, args.run)
        if args.run:
            for cutoff in (600, 900):
                replay(args.inputs, cutoff)
    else:
        if args.extract:
            batch = {
                k: extract(args.extract, k, a, step, cutoff, POINT, 4)
                for cutoff in (600, 900)
                for k, a, step in jobs(cutoff)
            }
            HOLDOUT.mkdir(exist_ok=True)
            for k, text in batch.items():
                (HOLDOUT / f"{k}.txt").write_text(text)
        for cutoff in (600, 900):
            replay(cutoff=cutoff)
