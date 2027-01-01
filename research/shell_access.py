"""Which unlabelled NV counts identify the tetrahedron violation fraction?

An exact estimator and an independent null-vector obstruction for the coarser
experiment. See docs/shell-access.md for the infinite-field construction.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import comb, gcd, prod

from probe_radius import V, neighbours, patch

A = tuple(sorted(set(permutations((0, 2, 2)))))
B = tuple(sorted(set(permutations((0, 4, 4)))))
C = tuple(sorted(set(permutations((2, 2, 4)))))
D = ((-2, 0, 2), (0, -2, 2))
GROUPS = (A, B, C, D)
# Coefficients of 3 times the four-sign moment, indexed by subset sizes in A,B,C,D.
TERMS = {
    (1, 1, 2, 0): 1,
    (2, 0, 2, 0): 1,
    (3, 1, 0, 0): -2,
    (3, 0, 1, 0): -2,
    (3, 0, 0, 1): -6,
    (2, 0, 0, 2): -3,
}


def symmetric(size, count, degree):
    """Sum over products of 'degree' signs, given the number of plus signs."""
    if not 0 <= count <= size:
        raise ValueError("the count must be between zero and the group size")
    return sum(
        (-1) ** j * comb(size - count, j) * comb(count, degree - j) for j in range(degree + 1)
    )


def abc_score(a, b, c):
    """Contribution of one joint (A,B,C) count to 3 mu."""
    return (
        symmetric(3, a, 1) * symmetric(3, b, 1) * symmetric(3, c, 2)
        + symmetric(3, a, 2) * symmetric(3, c, 2)
        - 2 * symmetric(3, a, 3) * (symmetric(3, b, 1) + symmetric(3, c, 1))
    )


def ad_score(a, d):
    """Contribution of one joint (A,D) count to 3 mu."""
    return -6 * symmetric(3, a, 3) * symmetric(2, d, 1) - 3 * symmetric(3, a, 2) * symmetric(
        2, d, 2
    )


def estimate(abc, ad, flip=0):
    """Unbiased estimate from two nonempty samples. Optional iid symmetric flip rate."""
    eta = 1 - 2 * Q(flip)
    if not 0 < eta <= 1:
        raise ValueError("use a known independent flip rate in [0,1/2)")
    abc, ad = list(abc), list(ad)
    if not abc or not ad:
        raise ValueError("both joint count samples must be nonempty")
    pair_sum = Q(sum(symmetric(3, a, 2) for a, _, _ in abc), len(abc))
    triples = Q(sum(abc_score(*counts) for counts in abc), len(abc))
    pairs = Q(sum(ad_score(*counts) for counts in ad), len(ad))
    return (5 + 2 * pair_sum / eta**2 - (triples + pairs) / eta**4) / 8


# Sublattice-preserving signed permutations. The affine map x -> V-x
# first moves a B quartet to A without changing its crystal orbit.
ROTATIONS = tuple(
    (p, signs)
    for p in permutations(range(3))
    for signs in product((-1, 1), repeat=3)
    if prod(signs) == 1
)


@cache
def images(site):
    xyz = tuple(1 - x for x in site) if site[0] % 2 else site
    # Coordinate differences lie in [-8,8]. Balanced base 17 is injective.
    if max(map(abs, xyz)) > 4:
        raise ValueError("the encoding is restricted to this patch")
    return tuple(
        sum(s * xyz[i] * w for i, s, w in zip(p, signs, (289, 17, 1), strict=True))
        for p, signs in ROTATIONS
    )


def shape(quartet):
    """Canonical code modulo space-group operations for a single-sublattice quartet."""
    if len({s[0] % 2 for s in quartet}) != 1:
        raise ValueError("use one sublattice")

    def normalize(row):
        a, b, c, d = sorted(row)
        return b - a, c - a, d - a

    return min(map(normalize, zip(*map(images, quartet), strict=True)))


TETRA = shape(neighbours(V))


def score_expansion():
    """Group all quartet terms of the estimator by their actual crystal orbit."""
    result = Counter()
    for sizes, coefficient in TERMS.items():
        choices = [combinations(g, k) for g, k in zip(GROUPS, sizes, strict=True)]
        for groups in product(*choices):
            result[shape(sum(groups, ()))] += coefficient
    return {k: v for k, v in result.items() if v}


def incidence():
    """Count all occurrences by count signature (row) and crystal orbit (column)."""
    matrix = defaultdict(Counter)
    for parity in (0, 1):
        points = sorted(x for x in patch(19) if x[0] % 2 == parity)
        for q in combinations(points, 4):
            signature = tuple(sorted(tuple(sorted(x)) for x in q))
            matrix[shape(q)][signature] += 1
    return matrix


def eliminate(source, pivot, key):
    """Cancel one coefficient using integers only, then remove any common factor."""
    a, b = source[key], pivot[key]
    result = {k: b * v for k, v in source.items()}
    for k, v in pivot.items():
        result[k] = result.get(k, 0) - a * v
    divisor = gcd(*result.values())
    return {k: v // divisor for k, v in result.items() if v}


def obstruction(matrix):
    """Reduce the tetrahedron column last, keeping a certificate in negative rows."""
    signatures = sorted({s for col in matrix.values() for s in col})
    index = {s: i for i, s in enumerate(signatures)}
    order = sorted((k for k in matrix if k != TETRA), key=lambda k: (len(matrix[k]), k))
    order.append(TETRA)
    pivots = {}
    for number, key in enumerate(order):
        column = {index[s]: v for s, v in matrix[key].items()}
        column[-1 - number] = 1
        while True:
            lead = min((i for i in column if i >= 0), default=None)
            if lead is None:
                break
            if lead not in pivots:
                if key == TETRA:
                    raise ValueError("no obstruction from these signatures")
                pivots[lead] = column
                break
            column = eliminate(column, pivots[lead], lead)
    witness = {order[-i - 1]: v for i, v in column.items()}
    return (len(signatures), len(order), len(pivots)), witness


def verify(matrix, witness):
    """Recheck the null relation directly, independently of the reduction."""
    if not witness.get(TETRA):
        return False
    residual = Counter()
    for orbit, weight in witness.items():
        for signature, n in matrix[orbit].items():
            residual[signature] += weight * n
    return not any(residual.values())


def check():
    assert score_expansion() == {TETRA: 3}
    matrix = incidence()
    dimensions, witness = obstruction(matrix)
    print("Signatures, quartet orbits, rank", dimensions)
    print("Nonzero coefficients", len(witness), "tetrahedron coefficient", witness[TETRA])
    print("Largest coefficient magnitude", max(map(abs, witness.values())))
    assert dimensions == (271, 628, 205)
    assert verify(matrix, witness)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    check()
