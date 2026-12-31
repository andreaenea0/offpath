"""Exact kernel of *all* full matrices on h=0 and k=0, for mp-2951.

No reciprocal mesh is used. Each row or column sum is one Fourier coefficient
of a plane restriction. See docs/four.md for the norm and moment identities.
"""

import argparse
import json
from collections import Counter
from itertools import product

import numpy as np
from flint import fmpz_mat
from four import DATA, GLIDE, INVERSION, PROBES, TWO, require

from offpath import from_phonopy, load_phonopy
from offpath.stars import StarPlan


def squares(rows):
    # The signed corners + - - + have zero projected sums on both planes.
    anchors = sorted(
        (x, y, z)
        for x, y, z in rows
        if all((x + i, y + j, z) in rows for i, j in product(range(2), repeat=2))
    )
    sums = []
    for omit in (0, 1):
        projected = [r[:omit] + r[omit + 1 :] for r in rows]
        sums.extend([[int(u == v) for u in projected] for v in set(projected)])
    require(len(rows) - fmpz_mat(sums).rank() == len(anchors), "incomplete square basis")
    if len(anchors) > 1:
        x, y, z = anchors[0]
        require(anchors == [(x, y, z), (x, y, z + 1)], "expected two adjacent layers")
    return anchors


def orbit(key, actions):
    """Transform doubled centers. Corner signs survive swaps and inversion."""
    i, j, x, y, z = key
    for g, op in enumerate([None, *actions]):
        u, v = i, j
        t = np.array([2 * x + 1, 2 * y + 1, 2 * z])
        if op is not None:
            u, v = op.permutation[[i, j]]
            t = op.rotation @ t + 2 * (op.shifts[j] - op.shifts[i])
        for reverse in [False, True]:
            out = (v, u, *(-t // 2)) if reverse else (u, v, *(t // 2))
            yield g, reverse, tuple(map(int, out))


def reduce_entries(keys, actions):
    """Eliminate all signed scalar equalities before imposing global moments.

    This independent count avoids assigning tensor dimensions by hand.
    For the twofold and mirror, tensor entries with just one y index change
    sign. Transpose swaps indices. An inconsistent sign forces a zero entry.
    """
    seen = set()
    columns = []
    for key in sorted(keys):
        for a, b in np.ndindex(3, 3):
            if (key, a, b) in seen:
                continue
            entries = {}
            zero = False
            for g, rev, out in orbit(key, actions):
                alpha, beta = (b, a) if rev else (a, b)
                label = (out, alpha, beta)
                sign = -1 if g in (2, 3) and (a == 1) != (b == 1) else 1
                zero |= entries.setdefault(label, sign) != sign
            require(not (seen & entries.keys()), "overlapping orbits")
            seen.update(entries)
            if not zero:
                total = [0] * 9
                for (_, alpha, beta), sign in entries.items():
                    total[3 * alpha + beta] += sign
                columns.append(total)
    require(len(seen) == 9 * len(keys), "incomplete action")
    return len(columns), fmpz_mat(columns).rank()


def check():
    s = from_phonopy(load_phonopy(DATA / "examples/2951.yaml.xz")).crystal
    plan = StarPlan(s, "8.193", PROBES, [INVERSION, GLIDE, TWO])
    grouped = {pair: squares(rows) for pair, rows in plan.expanded.support.items()}
    keys = {(*pair, *anchor) for pair, anchors in grouped.items() for anchor in anchors}
    counts = Counter()
    example = None
    for key in sorted(keys):
        images = list(orbit(key, plan.actions))
        require(all(v in keys for _, _, v in images), "square orbit leaves support")
        if key != min(v for _, _, v in images):
            continue
        fixed = tuple((g, rev) for g, rev, v in images if (g or rev) and v == key)
        kind = {
            (): "free",
            ((1, True),): "inversion_transpose",
            ((3, True),): "twofold_transpose",
            ((3, False),): "twofold",
        }[fixed]
        counts[kind] += 1
        # A distinct-site pair with no stabilizer and two complete layers
        # attains the lower singular value with skew blocks of either sign.
        i, j = key[:2]
        pairs = {v[:2] for _, _, v in images}
        if len(pairs) == 8 and len(grouped[i, j]) == 2 and example is None:
            example = [i, j]
    require(example is not None, "missing extremizer")
    before, rank = reduce_entries(keys, plan.actions)
    require(
        before
        == 9 * counts["free"]
        + 6 * (counts["inversion_transpose"] + counts["twofold_transpose"])
        + 5 * counts["twofold"],
        "dimension disagreement",
    )
    require((before, rank) == (473, 4), "unexpected dimension")
    return {
        "ordered_pairs_by_layer_count": dict(
            sorted(Counter(map(len, grouped.values())).items())
        ),
        "ordered_squares": len(keys),
        "orbits": dict(counts),
        "before_global_moment": before,
        "moment_rank": rank,
        "plane_kernel_dimension": before - rank,
        "extremizing_pair": example,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps(check(), indent=2) + "\n"
    dest = DATA / "planes.json"
    if args.write:
        dest.write_text(output)
    else:
        require(dest.read_text() == output, "plane transcript changed")
    print(output, end="")
