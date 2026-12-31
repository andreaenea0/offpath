"""Sharp local ambiguity certificates for two C2/c models. See docs/locality.md."""

import argparse
import hashlib
import json
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpz_mat
from tomography import DATA, RADII, require

from offpath import Model, from_phonopy, load_phonopy
from offpath.aliasing import SourceGrid, source_matrix
from offpath.cell import grid_order
from offpath.proof import _complex, _positive, _Series
from offpath.sampling import pair_support

# Coefficients at the opposite translations carry the opposite signs.
STENCIL = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 2, (1, 0, 1): -1, (0, 1, 1): -1}
STENCIL.update({tuple(-x for x in t): -w for t, w in STENCIL.items()})
M = (1, 1, -2)
# Integer lower endpoints in units of 10^-8 relative block error.
LOWER = {6340: 5515829, 2951: 42851082}
SCALE = 10**8
UNITS = 10**12
# Each line is offset/2 + t * direction. Integer offsets do not affect phases.
LINES = (
    ((0, 0, 0), (1, -1, 0)),
    ((-2, 0, 0), (1, -1, 0)),
    ((0, 0, 0), (1, 1, 0)),
    ((0, 0, 0), (1, 1, -1)),
    ((-2, 0, 1), (1, -1, 0)),
    ((0, 0, 1), (1, -1, 0)),
    ((0, 0, 0), (0, 0, 1)),
    ((0, 0, 0), (1, 0, -1)),
    ((0, 0, 0), (1, 0, 0)),
)


def check_lines(path):
    """Bound the separation from ideal segments by an exact endpoint check."""
    require(len(path) == len(LINES), "path mismatch")
    for segment, (offset, v) in zip(path, LINES):
        a = [Fraction(x, 2) for x in offset]
        j = v.index(1)
        parameters = []
        for _, q in segment:
            t = Fraction(q[j]) - a[j]
            parameters.append(t)
            require(
                all(
                    abs(Fraction(x) - b - t * d) < Fraction(1, 10**14)
                    for x, b, d in zip(q, a, v)
                ),
                "endpoint differs from ideal line",
            )
        require(parameters[0] != parameters[1], "empty segment")


def constraints(rows, grid):
    """Fourier uniqueness along lines and exact coset sums in the source cell."""
    r = np.asarray(rows)
    out = []
    for offset, v in LINES:
        freq = r @ v
        signs = 1 - 2 * ((r @ offset) % 2)
        out.extend(signs * (freq == k) for k in np.unique(freq))
    keys = (r @ grid.numerators.T) % grid.index
    _, ids = np.unique(keys, axis=0, return_inverse=True)
    out.extend((ids == k).astype(int) for k in np.unique(ids))
    return np.array(out)


def prove_kernel(model, support, grid):
    n = model.size // 3
    mask = (model.c.reshape(len(model.r), n, 3, n, 3) != 0).any(axis=(2, 4))
    for (i, j), rows in support.items():
        used = set(map(tuple, model.r[mask[:, i, j]]))
        require(used.issubset(rows), "archived model outside cutoff")
        A = constraints(rows, grid)
        require(len(rows) - fmpz_mat(A.tolist()).rank() == int(i == j), "unexpected kernel")
        if i == j:
            require(set(STENCIL).issubset(used), "missing original block")
            require(not (A @ np.array([STENCIL.get(t, 0) for t in rows])).any(), "bad stencil")
    r = np.array(list(STENCIL))
    w = np.array(list(STENCIL.values()))
    require(w.sum() == 0 and not (w @ r).any() and not ((r.T * w) @ r).any(), "bad moments")


def symmetry(crystal):
    """Site permutations and axial-vector signs, including the odd Fourier factor."""
    p = crystal.positions
    a = crystal.cell
    require(np.array_equal(a[0] * [1, -1, 1], a[1]) and a[2, 1] == 0, "unexpected axes")
    actions = []
    for swap in (False, True):
        for sign in (1, -1):
            image = sign * (p[:, [1, 0, 2]] if swap else p) + [0, 0, 0.5 if swap else 0]
            delta = image[:, None] - p
            t = np.rint(delta)
            ok = np.max(abs(delta - t), axis=2) < 1e-7
            require(
                (ok.sum(axis=0) == 1).all() and (ok.sum(axis=1) == 1).all(), "ambiguous sites"
            )
            perm = ok.argmax(axis=1)
            require(np.array_equal(crystal.masses[perm], crystal.masses), "species mismatch")
            signs = sign * np.array([-1, 1, -1] if swap else [1, 1, 1])
            actions.append((perm, signs, t[np.arange(len(p)), perm].astype(int)))
    return actions


def weights(model):
    """Site cap per unit of relative 3x3 Frobenius error. Use every signed image."""
    lut = dict(zip(map(tuple, model.r), model.c))
    caps = []
    for j in range(0, model.size, 3):
        norms = []
        for t, w in STENCIL.items():
            block = lut[t][j : j + 3, j : j + 3]
            squared = sum(arb(float(x)) ** 2 for x in block.flat)
            norms.append((squared / (2 * w * w)).sqrt())
        cap = norms[0]
        for x in norms[1:]:
            cap = cap.min(x)
        caps.append(cap)
    return caps


def gain(m, n):
    """The Fourier transform of the stencil is 2i times this sine sum."""
    return (
        sum(
            w * (arb(2 * sum(x * y for x, y in zip(t, m))) / n).sin_pi()
            for t, w in STENCIL.items()
        )
        / 2
    )


def skew(b):
    x, y, z = b
    return [[0, -z, y], [z, 0, -x], [-y, x, 0]]


def propose(model, n, actions, caps):
    """Search only. Proofs below allow arbitrary numerical proposals."""
    h = model.matrices(np.array(M) / n) + 0.25 * np.eye(model.size)
    factor = 2 * float(gain(M, n))
    pre = np.linalg.inv(np.linalg.cholesky(h))
    u = np.linalg.eigh(h)[1][:, 0].reshape(-1, 3)
    for _ in range(12):
        axis = -np.sign(factor) * np.cross(u.real, u.imag)
        axis *= (
            np.array(list(map(float, caps)))[:, None] / np.linalg.norm(axis, axis=1)[:, None]
        )
        axis = np.mean([axis[perm] * sign for perm, sign, _ in actions], axis=0)
        v = np.zeros_like(h)
        for j, b in enumerate(axis):
            v[3 * j : 3 * j + 3, 3 * j : 3 * j + 3] = 1j * factor * np.array(skew(b))
        reach = -1 / np.linalg.eigvalsh(pre @ v @ pre.conj().T)[0]
        u = np.linalg.eigh(h + reach * v)[1][:, 0].reshape(-1, 3)
    return axis, u


def envelopes(u, caps):
    """Exact majorants built from trial directions. H has spectrum 1/t,t,t."""
    norms = acb_mat(3 * len(u), 3 * len(u))
    for j, (v, cap) in enumerate(zip(u, caps)):
        vectors, s, _ = np.linalg.svd(np.stack([v.real, v.imag], axis=1))
        t = arb(float(s[0] / s[1]))
        a = [arb(float(x)) for x in vectors[:, 0]]
        norm = sum(x * x for x in a)
        require(t >= 1 and norm > 0, "invalid envelope")
        for r in range(3):
            for c in range(3):
                norms[3 * j + r, 3 * j + c] = cap * (
                    t * int(r == c) - (t - 1 / t) * a[r] * a[c] / norm
                )
    return norms


def glide_majorant(u, n, actions, caps):
    """Split only the perturbation. No exact symmetry is assumed of the archived fit."""
    perm, signs, offsets = actions[2]
    N = 3 * len(perm)
    require(
        np.array_equal(perm[perm], np.arange(len(perm))) and np.array_equal(signs, [-1, 1, -1]),
        "bad glide",
    )
    phases = 2 * (offsets @ M) - M[2]
    require(not (phases + phases[perm]).any(), "phases do not cancel")
    I = acb_mat(np.eye(N).tolist())
    J = acb_mat(N, N)
    B = acb_mat(N, N)
    for j, k in enumerate(perm):
        x = -arb(int(phases[j])) / n
        z = acb(x.cos_pi(), x.sin_pi())
        for a, s in enumerate((1, -1, 1)):
            J[3 * int(k) + a, 3 * j + a] = s * z
            B[3 * j + a, 3 * j + a] = caps[j]
    P = (I + J) * arb(0.5)
    Q = I - P
    return P * envelopes(u, caps) * P + Q * B * Q


def certify_ball(model, n, caps, upper, lower, majorant):
    """Exclude every order through n uniformly over the entire lower ball."""
    series = _Series(model)
    count = 0
    for d in range(1, n + 1):
        for m in grid_order(d):
            count += 1
            a = series.value([arb(x) / d for x in m])
            if d == n and m == M:
                a = a - majorant * (2 * abs(gain(m, d)) * lower)
            else:
                # The upper radius also excludes all orders strictly below n.
                penalty = 2 * abs(gain(m, d)) * upper
                for j, cap in enumerate(caps):
                    for k in range(3 * j, 3 * j + 3):
                        a[k, k] = a[k, k] - penalty * cap
            require(_positive(a, arb(0.25)), f"uniform bound inconclusive at {m}/{d}")
    return count


def certify_example(model, n, caps, upper, actions, b):
    """Prove admissibility of one rational perturbation and a negative quotient."""
    require(b.shape == (len(caps), 3) and b.dtype.kind == "i", "invalid candidate")
    for perm, s, _ in actions:
        require(np.array_equal(b[perm], b * s), "symmetry violation")
    a = _Series(model).value([arb(x) / n for x in M])
    factor = acb(0, 2 * gain(M, n))
    for j, (v, cap) in enumerate(zip(b.tolist(), caps)):
        require(arb(sum(x * x for x in v)) < (UNITS * upper * cap) ** 2, "over budget")
        block = skew(v)
        for r in range(3):
            for c in range(3):
                a[3 * j + r, 3 * j + c] += factor * block[r][c] / UNITS
    vector = np.linalg.eigh(np.array(a.tolist(), dtype=complex))[1][:, 0]
    col = acb_mat([[_complex(z)] for z in vector])
    row = col.conjugate().transpose()
    require((row * a * col)[0, 0].real + arb(0.25) * (row * col)[0, 0].real < 0, "no crossing")
    return b.tolist()


def certify(i, stored=None):
    path = DATA / "proofs" / f"{i}.json"
    record = json.loads(path.read_text())
    source = DATA / "examples" / f"{i}.yaml.xz"
    for f, key in [(source, "input_sha256"), (path.with_suffix(".npz"), "model_sha256")]:
        require(hashlib.sha256(f.read_bytes()).hexdigest() == record[key], "hash mismatch")
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as z:
        model = Model(z["r"], z["c"])
    ph = load_phonopy(source)
    crystal = from_phonopy(ph).crystal
    grid = SourceGrid(source_matrix(ph))
    check_lines(record["path"])
    radius = RADII[i][0]
    support = pair_support(crystal, radius)
    prove_kernel(model, support, grid)
    actions = symmetry(crystal)
    n = record["index"] - 1
    with ctx.workprec(110):
        caps = weights(model)
        lower = arb(LOWER[i]) / SCALE
        upper = arb(LOWER[i] + 1) / SCALE
        axis, u = propose(model, n, actions, caps)
        majorant = glide_majorant(u, n, actions, caps)
        if stored is None:
            b = np.rint(axis * (float(upper) - 1.0e-9) * UNITS).astype(np.int64)
        else:
            b = np.asarray(stored["axis_numerators"])
        witness = certify_example(model, n, caps, upper, actions, b)
        count = certify_ball(model, n, caps, upper, lower, majorant)
    return {
        "mp_id": i,
        "archive_sha256": record["model_sha256"],
        "cutoff_angstrom": radius,
        "ordered_pairs": len(support),
        "ambiguous_self_pairs": len(caps),
        "index_before": n + 1,
        "index_after": n,
        "threshold_thz": 0.5,
        "numerator": list(M),
        "checked_up_to_time_reversal": count,
        "relative_budget_numerators": [LOWER[i], LOWER[i] + 1],
        "budget_denominator": SCALE,
        "axis_denominator": UNITS,
        "axis_numerators": witness,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        records = [certify(i) for i in LOWER]
    else:
        stored = json.loads((DATA / "compact.json").read_text())
        records = [certify(i, row) for i, row in zip(LOWER, stored, strict=True)]
        require(records == stored, "certificate record differs from recomputed results")
    output = json.dumps(records, indent=2, allow_nan=False)
    print(output)
    if args.write:
        (DATA / "compact.json").write_text(output + "\n")
