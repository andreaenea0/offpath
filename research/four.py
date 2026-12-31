"""A four-matrix upper bound and a universal three-matrix obstruction.

See docs/four.md for the proof. Only the round trip is a floating-point
reconstruction. The lower bound never evaluates a wavevector.
"""

import argparse
import hashlib
import json

import numpy as np
from tomography import CUBE, DATA, RADII, phonopy_matrices, require

from offpath import from_phonopy, load_phonopy
from offpath.sampling import SamplingPlan
from offpath.stars import StarPlan

SWAP = np.eye(3, dtype=int)[[1, 0, 2]]
GLIDE = (SWAP, [0, 0, 0.5])
INVERSION = (-np.eye(3, dtype=int), [0, 0, 0])
TWO = (-SWAP, [0, 0, 0.5])
PROBES = ((0, 1, 0, 3), (0, 1, 1, 3), (0, 1, -1, 3), (2, 2, 1, 4))
BOUNDS = ("0.213", "16.494")


def reflected(r, k):
    x, y, z = r
    return (y + k, x - k, z)


def scalar_count(rows, k):
    """Count complete orbits of R -> S R + (k,-k,0) in the allowed set."""
    return len({min(r, reflected(r, k)) for r in rows if reflected(r, k) in rows})


def self_count(rows):
    # Closed under S and -I. The cosine orbit sums are real at every q.
    return len(
        {
            min((sign * a, sign * b, sign * z) for sign in (-1, 1) for a, b in [(x, y), (y, x)])
            for x, y, z in rows
        }
    )


def lower_bound(crystal, support, actions):
    """Use only the pair orbits with the stabilizers treated in the proof."""
    inv, glide, two = actions
    n = len(crystal.masses)
    require(np.array_equal(inv.permutation[glide.permutation], two.permutation), "not C2/c")
    require(
        np.array_equal(crystal.cell[0] * [1, -1, 1], crystal.cell[1])
        and crystal.cell[2, 1] == 0,
        "unexpected axes",
    )
    for op in actions:
        # Products of representatives may translate all sites by one common vector.
        p = op.permutation
        require(np.array_equal(p[p], np.arange(n)), "not an involution")
        shift = op.shifts @ op.rotation.T + op.shifts[p]
        require(np.all(shift == shift[0]), "inconsistent site action")
    cross = glide.shifts @ inv.rotation.T + inv.shifts[glide.permutation] - two.shifts
    require(np.all(cross == cross[0]), "inconsistent product")

    terms = []
    local = 0
    for (i, j), rows in sorted(support.items()):
        if i > j:
            continue

        def image(op, i=i, j=j):
            return tuple(sorted(map(int, op.permutation[[i, j]])))

        if any(image(op) < (i, j) for op in actions):
            continue
        fixed = [name for name, op in zip(("I", "G", "C2"), actions) if image(op) == (i, j)]
        if i == j:
            require(fixed in ([], ["C2"]), "unexpected site stabilizer")
            special = bool(fixed)
            local += 10 if special else 18
            tensor = 4 if special else 6
            count = self_count(rows)
            free = count - 3
            k = 0
        else:
            # One can discard unpaired translations. The retained set alone is enough.
            count, k = max(
                (scalar_count(rows, t), t) for t in {x - y for x, y, _ in rows} | {0}
            )
            free = count - 6
            if free <= 0:
                continue
            if not fixed:
                tensor = 9
            elif fixed == ["I"] and inv.permutation[i] == j:
                require(np.array_equal(inv.shifts[i], inv.shifts[j]), "inversion phase")
                tensor = 6
            elif fixed == ["C2"] and two.permutation[i] == j:
                require(tuple(two.shifts[i] - two.shifts[j]) == (k, -k, 0), "twofold shift")
                tensor = 6
            else:
                continue
        if free > 0:
            terms.append(
                {
                    "pair": [i, j],
                    "stabilizer": fixed,
                    "k": k,
                    "scalar_orbits": count,
                    "tensor_dim": tensor,
                    "contribution": tensor * free,
                }
            )
    total = sum(x["contribution"] for x in terms)
    # Symmetric pairs of Cartesian indices have four even and two odd components.
    global_moment = 4**2 + 2**2
    return {
        "terms": terms,
        "before_moments": total,
        "local_constraints_at_most": local,
        "global_constraints_at_most": global_moment,
        "nullity_at_least": total - local - global_moment,
    }


def mesh_check(crystal, radius, glide):
    plan = SamplingPlan(crystal, radius, CUBE)
    missing = plan.report()["deficient_pairs"]
    require(missing == [[4, 7, 1], [5, 6, 1], [6, 5, 1], [7, 4, 1]], "different grid kernel")
    for i, j in [(4, 7), (5, 6)]:
        rows = plan.support[i, j]
        require((0, 0, -1) in rows and (0, 0, 2) in rows, "missing collision")
        require(
            tuple(glide.permutation[[i, j]]) == (j, i)
            and tuple(glide.shifts[j] - glide.shifts[i]) == (0, 0, -1),
            "glide must swap the two translations after transposition",
        )
    # See the text for why the two local rotational conditions force B ~ a3 a3^T.
    require(crystal.cell[2, 1] == 0, "third vector must be in the mirror plane")
    return missing


def check(i):
    path = DATA / f"examples/{i}.yaml.xz"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    require(
        digest == json.loads((DATA / f"proofs/{i}.json").read_text())["input_sha256"],
        "different input",
    )
    ph = load_phonopy(path)
    crystal = from_phonopy(ph).crystal
    radius = RADII[i][0]
    plan = StarPlan(crystal, radius, PROBES, [GLIDE])
    upper = plan.report(bounds=BOUNDS)
    require(upper["full_rank"] and upper["bounds_proved"], "upper bound failed")
    obs = phonopy_matrices(ph, plan.points)
    direct = phonopy_matrices(ph, plan.expanded.points)
    model, residual = plan.fit(obs)
    holdout = np.random.default_rng(42).uniform(-0.5, 0.5, size=(128, 3))
    err = {
        "glide": float(abs(plan.expand(obs) - direct).max()),
        "fit": residual,
        "holdout": float(abs(model.matrices(holdout) - phonopy_matrices(ph, holdout)).max()),
    }
    require(max(err.values()) < 1e-8, "round trip failed")
    result = {
        "mp_id": i,
        "source_sha256": digest,
        "radius_angstrom": radius,
        "probes": PROBES,
        "strict_gram_bounds": BOUNDS,
        "expanded": upper,
    }
    if i == 2951:
        all_ops = StarPlan(crystal, radius, PROBES, [INVERSION, GLIDE, TWO])
        lower = lower_bound(crystal, plan.expanded.support, all_ops.actions)
        require(lower["nullity_at_least"] == 52, "three-point obstruction changed")
        result["any_three"] = lower
        result["mesh_before_rotations"] = mesh_check(crystal, radius, plan.actions[0])
        # A null model on the smaller support embeds in every larger support.
        # Full rank on the larger one is inherited by every subset.
        lo, hi = "8.09998", "8.24272"
        small = StarPlan(crystal, lo, PROBES, [INVERSION, GLIDE, TWO])
        floor = lower_bound(crystal, small.expanded.support, small.actions)
        large = StarPlan(crystal, hi, PROBES, [GLIDE])
        require(
            floor["nullity_at_least"] >= 2 and large.report()["full_rank"],
            "optimality window failed",
        )
        result["optimality_window_angstrom"] = [lo, hi]
        result["lower_endpoint"] = floor
    print(i, "maximum errors in THz^2", err)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps([check(i) for i in RADII], indent=2) + "\n"
    dest = DATA / "four.json"
    if args.write:
        dest.write_text(output)
    else:
        require(dest.read_text() == output, "proof transcript changed")
