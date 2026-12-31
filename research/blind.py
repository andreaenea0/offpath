"""Build a reciprocal C2/c perturbation invisible at any supplied triple.

This is a numerical illustration. four.py proves the dimension bound without
an SVD. The output is a difference of models, with arbitrary overall scale.
"""

import argparse
from pathlib import Path

import numpy as np
from four import DATA, GLIDE, INVERSION, PROBES, TWO, lower_bound, reflected, require

from offpath import Model, from_phonopy, load_phonopy
from offpath.stars import StarPlan


def scalar_basis(term, rows, q):
    """Orthonormal orbit coefficients, retaining only the guaranteed nullity."""
    k = term["k"]
    i, j = term["pair"]
    orbits = set()
    for r in rows:
        other = reflected(r, k)
        if other not in rows:
            continue
        orbit = {r, other}
        if i == j:
            orbit.update(tuple(-x for x in v) for v in (r, other))
        orbits.add(tuple(sorted(orbit)))
    groups = sorted(orbits)
    phases = np.exp(2j * np.pi * q @ np.array(rows).T)
    incidence = np.array([[r in g for g in groups] for r in rows], dtype=float)
    incidence /= np.linalg.norm(incidence, axis=0)
    y = phases @ incidence
    _, _, vt = np.linalg.svd(np.vstack([y.real, y.imag]), full_matrices=True)
    return incidence @ vt[3 if i == j else 6 :].T


def tensors(term):
    i, j = term["pair"]
    two = "C2" in term["stabilizer"]
    sign = [-1, 1, -1]
    for a, b in np.ndindex(3, 3):
        v = np.zeros((3, 3))
        v[a, b] = 1
        if i == j or term["stabilizer"]:
            if a > b or (i == j and two and sign[a] != sign[b]):
                continue
            v[b, a] = sign[a] * sign[b] if two else 1
        yield v / np.linalg.norm(v)


def extend(term, support, actions, q):
    """Return all related unweighted pair blocks, with basis index last."""
    i, j = term["pair"]
    rows = support[i, j]
    f = scalar_basis(term, rows, q)
    z = np.stack(list(tensors(term)), axis=-1)
    blocks = (f[:, None, None, :, None] * z[None, :, :, None, :]).reshape(len(rows), 3, 3, -1)
    require(blocks.shape[-1] == term["contribution"], "wrong number of directions")
    result = {}
    for op in [None, *actions]:
        u, v = i, j
        images = np.array(rows)
        values = blocks
        if op is not None:
            u, v = op.permutation[[i, j]]
            images = images @ op.rotation.T + op.shifts[j] - op.shifts[i]
            w = op.cartesian
            values = np.einsum("ab,rbcf,dc->radf", w, blocks, w)
        for t, b in zip(images, values):
            for key, block in [((u, v, tuple(t)), b), ((v, u, tuple(-t)), b.swapaxes(0, 1))]:
                existing = result.setdefault(key, block)
                require(abs(existing - block).max() < 1e-12, "inconsistent orbit")
    return result


def moments(s, blocks):
    k = next(iter(blocks.values())).shape[-1]
    local = np.zeros((len(s.masses), 2, 3, 3, k))
    global_second = np.zeros((3, 3, 3, 3, k))
    for (i, j, t), v in blocks.items():
        r = (s.positions[j] - s.positions[i] + t) @ s.cell
        local[i, 0] += v
        local[i, 1] += np.cross(r[None, :, None], v, axis=1)
        global_second += np.einsum("abn,c,d->abcdn", v, r, r)
    return np.vstack([local.reshape(-1, k), global_second.reshape(-1, k)])


def witness(q):
    q = np.asarray(q, dtype=float)
    if q.shape != (3, 3) or not np.isfinite(q).all():
        raise ValueError("supply exactly three finite wavevectors")
    q = q % 1
    s = from_phonopy(load_phonopy(DATA / "examples/2951.yaml.xz")).crystal
    plan = StarPlan(s, "8.193", PROBES, [INVERSION, GLIDE, TWO])
    support = plan.expanded.support
    bound = lower_bound(s, support, plan.actions)
    pieces = [extend(term, support, plan.actions, q) for term in bound["terms"]]
    constraints = np.hstack([moments(s, blocks) for blocks in pieces])
    _, values, vt = np.linalg.svd(constraints, full_matrices=False)
    keep = bound["nullity_at_least"]
    require(values[-keep] < 1e-9, "fewer than the guaranteed number of null directions")
    # Use one reproducible linear combination. Degenerate SVD bases can rotate.
    coeff = vt[-keep:].T @ np.random.default_rng(42).standard_normal(keep)
    lookup = sorted(set().union(*support.values()))
    c = np.zeros((len(lookup), 3 * len(s.masses), 3 * len(s.masses)))
    delta = {}
    for blocks, term in zip(pieces, bound["terms"]):
        k = term["contribution"]
        for (i, j, t), b in blocks.items():
            require((i, j, t) not in delta and t in support[i, j], "bad orbit")
            h = b @ coeff[:k]
            delta[i, j, t] = h[:, :, None]
            c[lookup.index(t), 3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = h / np.sqrt(
                s.masses[i] * s.masses[j]
            )
        coeff = coeff[k:]
    err = float(abs(moments(s, delta)).max())
    require(err < 1e-9, "moment check failed")
    rev = [lookup.index(tuple(-x for x in t)) for t in lookup]
    c = (c + c[rev].transpose(0, 2, 1)) / 2
    m = Model(lookup, c / np.linalg.norm(c), s)
    signal = m.matrices(plan.points)
    require(abs(m.matrices(q)).max() < 1e-10, "visible on input triple")
    require(
        abs(m.matrices(plan.expanded.points) - plan.expand(signal)).max() < 1e-10,
        "covariance check failed",
    )
    require(abs(signal).max() > 1e-3, "missing fourth-point signal")
    return m, plan.points


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--q", type=float, nargs=9, help="three rows in primitive reciprocal coordinates"
    )
    parser.add_argument("--save", type=Path, help="new NPZ path for mass-weighted coefficients")
    args = parser.parse_args()
    triple = (
        np.array(args.q).reshape(3, 3)
        if args.q is not None
        else np.random.default_rng(47).uniform(-0.5, 0.5, (3, 3))
    )
    model, points = witness(triple)
    print("triple", triple)
    print("max |delta D| at the three inputs", abs(model.matrices(triple)).max())
    print("max |delta D| at each design point", abs(model.matrices(points)).max(axis=(1, 2)))
    if args.save:
        with args.save.open("xb") as f:
            np.savez_compressed(f, r=model.r, c=model.c, q=triple)
