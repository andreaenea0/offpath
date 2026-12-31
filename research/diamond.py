"""Independent integer and archived-force checks for the diamond designs."""

import gzip
import json
from itertools import combinations, product
from math import gcd

import numpy as np
from replication import DATA, extract, harmonic, subset

from offpath.diamond import DiamondPlan, operations


def misses(normals):
    """Does the intersection of these congruences miss a whole cubic star?"""
    for point in product(range(4), repeat=3):
        if all(any(int((o @ point) @ v) % m for m, v in normals) for o, _, _ in operations()):
            return True
    return False


def obstructions():
    """Exhaust even the ambient integer lattice before imposing target periods.

    A test vector with entries in 0..3 suffices in each case below. Canonical
    signs select a single representative of each prime-index hyperplane.
    """
    for p, expected in [(2, 3), (3, 6), (5, 0), (7, 0)]:
        candidates = [
            (p, np.array(v))
            for v in product(range(p), repeat=3)
            if any(v) and next(x for x in v if x) == 1
        ]
        hits = [a for a in candidates if not misses([a])]
        if len(hits) != expected or any(np.count_nonzero(v) != 2 for _, v in hits):
            raise ArithmeticError(f"unexpected covering hyperplanes mod {p}")
        if p == 2:
            retained = hits
        if p == 3:
            retained += hits
    for a, b in combinations(retained, 2):
        if not misses([a, b]):
            raise ArithmeticError("an intersection survived")
    for p in (2, 3):
        for v in product(range(p * p), repeat=3):
            if gcd(p, *v) == 1 and not misses([(p * p, np.array(v))]):
                raise ArithmeticError(f"surviving cyclic quotient at {v}")


def tight_frame(n):
    """Check all inverse images and frame Grams using integers only."""
    plan = DiamondPlan(n)
    size = 2 * n
    points = plan.target.numerators // (plan.target.index // size)
    measured = plan.sample.numerators // (plan.sample.index // size)
    ids = {tuple(q): i for i, q in enumerate(points)}
    # u = a + sqrt(2) b. Test the rational and irrational parts separately.
    a = np.array([1, 1, 1]) if n % 3 else np.array([0, 0, 1])
    b = np.zeros(3, dtype=int) if n % 3 else np.array([1, 0, 0])
    rational = np.zeros((len(points), 3, 3), dtype=int)
    mixed = np.zeros_like(rational)
    for o, r, _ in operations():
        i = [ids[tuple(q)] for q in measured @ r.T % size]
        s, t = o @ a, o @ b
        rational[i] += np.outer(s, s) + 2 * np.outer(t, t)
        mixed[i] += np.outer(s, t) + np.outer(t, s)
    np.testing.assert_array_equal(mixed, 0)
    np.testing.assert_array_equal(rational, plan.count[:, None, None] * np.eye(3, dtype=int))
    np.testing.assert_equal(plan.count.min(), 8 if n % 3 else 4)
    np.testing.assert_equal(plan.count.max(), 24)


def round_trip():
    plan = DiamondPlan()
    rows = subset(1)
    records = json.loads(gzip.decompress((DATA / "images-1.json.gz").read_bytes()))["records"]
    for k in ("mp-66", "mp-149", "mp-149-2"):
        raw = gzip.decompress((DATA / f"{k}.xml.gz").read_bytes())
        if extract(raw, rows[k]) != records[k]:
            raise ArithmeticError(f"XML projection changed for {k}")
        _, symbols, translations, fc = harmonic(raw, rows[k])
        phase = np.exp(2j * np.pi * plan.target.points @ translations.T)
        # Uniform species, so mass and unit conversion cancel in the ratio.
        d = np.einsum("qt,itjab->qiajb", phase, fc).reshape(-1, 6, 6)
        np.testing.assert_allclose(d, d.conj().swapaxes(1, 2), atol=1e-12)
        error = np.linalg.norm(d - plan.decode(plan.predict(d))) / np.linalg.norm(d)
        print(k, symbols[0], "relative matrix error", error)
        if error > 1e-10:
            raise ArithmeticError("round trip failed")


if __name__ == "__main__":
    obstructions()
    for n in range(1, 13):
        tight_frame(n)
    round_trip()
