"""Reproduce the two silicon protocols from raw CP2K force transcripts."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
from matched import SILICON, cell, load_phonopy, readout

from offpath import from_phonopy
from offpath.axial import axial_vectors, circular_trace
from offpath.diamond import DiamondPlan, operations

A = (0, 1, 3)
W = (1, 2, 3)
PLAN = DiamondPlan()
POINTS = PLAN.target.points
ID = {tuple(q): i for i, q in enumerate(np.rint(4 * POINTS).astype(int))}
norm = np.linalg.norm


def relative(y, ref):
    return float(norm(y - ref) / norm(ref))


def integer_rank(rows):
    """Three columns with entries at most two. Exact minors fit in int64."""
    rows = np.array(rows, dtype=int).reshape(-1, 3)
    nonzero = rows[np.any(rows, axis=1)]
    if not len(nonzero):
        return 0
    normals = np.cross(rows, nonzero[0])
    normals = normals[np.any(normals, axis=1)]
    if not len(normals):
        return 1
    return 3 if np.any(rows @ normals[0]) else 2


def odd_field(amp_a, amp_w):
    """Expand two real observations to all axial vectors on both sites."""
    field = np.zeros((len(ID), 3))
    amplitudes = {A: np.array([0, amp_a, amp_a]), W: np.array([0, amp_w, 0])}
    seen = set()
    for q in ID:
        if q in seen:
            continue
        maps, rows = {}, []
        for (o, r, _), sign in product(operations(), (-1, 1)):
            target = tuple(sign * r @ q % 4)
            det = int(o[0] @ np.cross(o[1], o[2]))
            t = sign * det * o
            if target in maps:
                rows.extend(t - maps[target])
            maps[target] = t
        if 3 - integer_rank(rows) != int(q in amplitudes):
            raise ArithmeticError("unexpected axial dimension")
        vector = amplitudes.get(q, np.zeros(3))
        np.testing.assert_allclose(np.asarray(rows) @ vector, 0, atol=1e-14)
        for k, t in maps.items():
            field[ID[k]] = t @ vector
        seen.update(maps)
    return np.stack((field, -field), axis=1)


def odd(d):
    return np.stack([axial_vectors(d[:, i : i + 3, i : i + 3].imag) for i in [0, 3]], axis=1)


def reference():
    ph = load_phonopy(SILICON)
    d = from_phonopy(ph).matrices(POINTS)
    a, w = d[[ID[A], ID[W]], 0, 2].imag
    np.testing.assert_allclose(odd_field(a, w), odd(d), atol=1e-11)
    vals, vec = np.linalg.eigh(d[ID[W]])
    np.testing.assert_allclose(vals[::2], vals[1::2], atol=1e-11)
    traces = np.array([circular_trace(vec[:, i : i + 2]) for i in range(0, 6, 2)])
    np.testing.assert_allclose(traces.sum(0), 0, atol=1e-12)
    np.testing.assert_allclose(
        np.einsum("i,ijk->jk", vals[::2], traces), 2 * odd(d)[ID[W]], atol=1e-11
    )
    np.testing.assert_allclose(traces[1, :, 1], [-1, 1], atol=1e-12)
    print("NIMS A, W, W diagonal", a, w, d[ID[W], 2, 2].real)
    print("W doublets (THz) and local y traces", np.sqrt(vals[::2]), traces[:, :, 1])
    return d


def small(d, suffix):
    wp = readout("siw" + suffix)
    ap = readout("sia" + suffix)
    z = wp[2][0]
    a, w = ap[2][0][0, 0].imag, z[0, 0].imag
    lam = z[0, 2].real - w
    print("8 atoms", suffix or "32", "A, W, W diagonal", a, w, z[0, 2].real)
    print("frequency", np.sqrt(lam), "relative odd error", relative(odd_field(a, w), odd(d)))
    print("sum defects W, A", [v[1] for v in wp.values()], ap[2][1])
    if 0 in wp:
        x = wp[0][0]
        u = np.array([[1, 0, 1j], [0, 0, 0]]) / np.sqrt(2)
        r = (x + 1j * z) / np.sqrt(2) - lam * u
        print("reverse W and diagonal", -x[0, 2].imag, x[0, 0].real)
        print("relative eigen residual, B leakage", norm(r) / lam, norm(r[1]) / lam)
        if norm(r) / lam > 1e-3:
            raise ArithmeticError("W circular eigenvector test failed")
    return np.array([a, w])


def reduced(name):
    np.testing.assert_array_equal(cell(name), PLAN.sample.matrix)
    y, defect = readout(name)[111]
    y = y.reshape(-1, 6)
    d = PLAN.decode(y, hermitian=False)
    h = PLAN.decode(y)
    print(
        name,
        "sum defect",
        defect,
        "raw Hermiticity defect",
        relative(d, d.conj().transpose(0, 2, 1)),
    )
    print(
        "fit before and after projection",
        relative(PLAN.predict(d), y),
        relative(PLAN.predict(h), y),
    )
    return h


def holdout(d):
    np.testing.assert_array_equal(cell("full"), PLAN.target.matrix)
    raw, defect = readout("full")[2]
    observed = raw.reshape(-1, 6)
    print("64 atoms, sum defect", defect)
    prediction = d[:, :, 2]
    ablation = prediction.copy()
    ablation[:, :3] = ablation[:, :3].real
    present = np.zeros(len(d), dtype=bool)
    present[PLAN.measured] = True
    for where in (present, ~present):
        err = relative(prediction[where], observed[where])
        deleted = relative(ablation[where], observed[where])
        local = relative(prediction[where, :3].imag, observed[where, :3].imag)
        print("present" if where[0] else "absent", "error, deletion, odd", err, deleted, local)
        if not where[0] and not err < deleted:
            raise ArithmeticError("missing-point control changed")
    return observed


def third_test(output=None):
    plan = DiamondPlan(3)
    np.testing.assert_array_equal(cell("third"), plan.sample.matrix)
    y, defect = readout("third")["mix"]
    y = y.reshape(-1, 6)
    d = plan.decode(y)
    q = np.array([1, 2, 1]) / 3
    target = np.flatnonzero((plan.target.points == q).all(axis=1)).item()
    if target in plan.measured or plan.count[target] != 4:
        raise ArithmeticError("point must be in a least-sampled star and absent")
    predicted = d[target]
    direct = [readout(name) for name in ("checka", "checkb")]
    raw = np.column_stack([site[j][0].ravel() for site in direct for j in range(3)])
    blocks = np.stack([raw[:3, :3], raw[3:, 3:]]).imag
    expected = np.stack([predicted[:3, :3], predicted[3:, 3:]]).imag
    projected = (raw + raw.conj().T) / 2
    print("72 atoms, sum defect and input residual", defect, relative(plan.predict(d), y))
    print("6 atoms, defects by site", [[site[j][1] for j in range(3)] for site in direct])
    print("raw Hermiticity defect", relative(raw, raw.conj().T))
    print(
        "whole and imaginary same-site errors",
        relative(predicted, raw),
        relative(expected, blocks),
    )
    print("measured diagonal-site imaginary norm", norm(blocks))
    print("predicted frequencies", np.sqrt(np.linalg.eigvalsh(predicted)))
    print("measured frequencies", np.sqrt(np.linalg.eigvalsh(projected)))
    if output:
        export(d, output, plan)
    return predicted, raw


def export(d, folder, plan=PLAN):
    """Write a full-cell Phonopy model and check the reloaded complex matrices."""
    import phonopy

    ph = load_phonopy(SILICON)
    mass = ph.primitive.masses[0]
    k = d * (mass / ph.unit_conversion_factor**2)
    model = plan.to_phonopy(
        k, symbol="Si", lattice_constant=2 * ph.primitive.cell[0, 1], mass=mass
    )
    folder.mkdir(parents=True)
    file = folder / "phonopy_params.yaml"
    model.save(file, settings={"force_constants": True})
    loaded = phonopy.load(file, symmetrize_fc=False, is_nac=False)
    test = from_phonopy(loaded).matrices(plan.target.points)
    np.testing.assert_allclose(test, d, atol=1e-10, rtol=0)
    print("export round trip, relative", relative(test, d))


def replay(quick=False, output=None):
    d = reference()
    previous = None
    for suffix in ("", "256") if quick else ("", "256", "864"):
        h = reduced("diamond" + suffix)
        amplitudes = h[[ID[A], ID[W]], 0, 2].imag
        np.testing.assert_allclose(odd_field(*amplitudes), odd(h), atol=1e-10)
        print(
            "relative errors versus NIMS, total and odd",
            relative(h, d),
            relative(odd(h), odd(d)),
        )
        print(
            "A and W", amplitudes, "W frequencies", np.sqrt(np.linalg.eigvalsh(h[ID[W]]))[::2]
        )
        if suffix != "864":
            print("difference from small-cell amplitudes", amplitudes - small(d, suffix))
        if previous is not None:
            print(
                "change over previous, total and odd",
                relative(h, previous),
                relative(odd(h), odd(previous)),
            )
        elif not quick:
            holdout(h)
        previous = h
    if output:
        export(previous, output)
    if not quick:
        third_test(output / "108" if output else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quick", action="store_true", help="use only the first two meshes and small cells"
    )
    parser.add_argument(
        "--export",
        type=Path,
        help="new directory for the finest 32-point model and the 108-point model",
    )
    args = parser.parse_args()
    replay(args.quick, args.export)
