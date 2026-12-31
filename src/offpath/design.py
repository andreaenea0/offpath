"""Maximise periodic-image separation subject to measuring at least one q ≠ −q."""

from functools import cache
from itertools import product
from math import gcd, isqrt, prod, sqrt

import numpy as np

from .aliasing import SourceGrid
from .cell import kernel


def _hermite(n):
    """One upper triangular row Hermite normal form per index-n sublattice."""
    for a in range(1, n + 1):
        for d in range(1, n // a + 1):
            if n % (a * d) == 0:
                f = n // (a * d)
                for b, c, e in product(range(d), range(f), range(f)):
                    yield ((a, b, c), (0, d, e), (0, 0, f))


@cache
def _catalogue(n):
    """A bit at position j means the translation belongs to candidate j."""
    translations = np.array(list(product(range(n), repeat=3)))
    cells, keys, masks, pairs = [], {}, [0] * n**3, []
    for j, h in enumerate(_hermite(n)):
        grid = SourceGrid(h)
        key = grid.numerators.tobytes()
        if key in keys:
            raise ArithmeticError("duplicate dual lattice")
        keys[key] = j
        cells.append(h)
        pairs.append(grid.parity()["opposite_pairs"])
        same_image = np.all((translations @ grid.numerators.T) % n == 0, axis=1)
        for k in np.flatnonzero(same_image):
            masks[k] |= 1 << j
    return cells, keys, masks, pairs


def _dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def _metric(cell):
    a = np.asarray(cell, dtype=float)
    if a.shape != (3, 3) or not np.isfinite(a).all():
        raise ValueError("expected three finite primitive lattice vectors")
    # Binary denominators are powers of two. Use one exact common scale.
    scale = max(x.as_integer_ratio()[1] for x in a.ravel().tolist())

    def scaled(x):
        num, den = x.as_integer_ratio()
        return num * (scale // den)

    rows = [[scaled(x) for x in row] for row in a.tolist()]
    gram = [[_dot(x, y) for y in rows] for x in rows]
    cofactor = []
    for i, j in [(1, 2), (2, 0), (0, 1)]:
        cofactor.append(gram[i][i] * gram[j][j] - gram[i][j] ** 2)
    det = (
        gram[0][0] * cofactor[0]
        - gram[0][1] * (gram[0][1] * gram[2][2] - gram[1][2] * gram[0][2])
        + gram[0][2] * (gram[0][1] * gram[1][2] - gram[0][2] * gram[1][1])
    )
    if det <= 0:
        raise ValueError("singular primitive lattice")
    return gram, cofactor, det, scale


def _shortest(cell, n, masks, count):
    """First nonzero vector of each sublattice in a common expanding ball."""
    g, cofactor, det, scale = _metric(cell)
    limit = 4 * min(g[i][i] for i in range(3))
    unseen = (1 << count) - 1
    lengths = [None] * count
    while unseen:
        # Cauchy-Schwarz on the columns of the inverse primitive basis.
        bounds = [isqrt(limit * c // det) for c in cofactor]
        if prod(2 * k + 1 for k in bounds) > 2_000_000:
            raise ValueError("ill-conditioned lattice, reduce the primitive basis first")
        vectors = []
        for x, y, z in product(*(range(-k, k + 1) for k in bounds)):
            if (x, y, z) <= (0, 0, 0):
                continue
            mask = masks[((x % n) * n + y % n) * n + z % n] & unseen
            if not mask:
                continue
            d = x * x * g[0][0] + y * y * g[1][1] + z * z * g[2][2]
            d += 2 * (x * y * g[0][1] + x * z * g[0][2] + y * z * g[1][2])
            if d <= limit:
                vectors.append((d, mask))
        for d, mask in sorted(vectors):
            hit = mask & unseen
            unseen ^= hit
            while hit:
                bit = hit & -hit
                lengths[bit.bit_length() - 1] = d
                hit ^= bit
        limit *= 2
    return lengths, scale


def nested_cell(matrix, m, n):
    """Smallest row lattice by index retaining the entire source grid and m/n."""
    source = matrix if isinstance(matrix, SourceGrid) else SourceGrid(matrix)
    if source.contains(m, n):
        return source.matrix.copy()
    # Restrict the character R -> exp(2πi R·m/n) to R = t S.
    sm = [sum(a * int(b) for a, b in zip(row, m)) % n for row in source.matrix.tolist()]
    common = gcd(n, *sm)
    h, _ = kernel(tuple(x // common for x in sm), n // common)
    result = h.astype(object) @ source.matrix.astype(object)
    return np.asarray(result, dtype=np.int64)


def design_cell(primitive, matrix, *, require=None):
    """Return a same-index alternative with at least one non-self-inverse pair.

    Both bases use rows. Supply primitive lattice vectors in Å and an integer
    supercell matrix of index 3 to 8. Maximise the shortest lattice translation,
    then the number of opposite pairs, then prefer the first Hermite form.
    Optionally require a point specified as ((h, k, l), denominator).
    Rankings are exact for the supplied binary64 metric. Point symmetry, force
    costs and sensitivity to a specific perturbation are separate questions.
    """
    source = matrix if isinstance(matrix, SourceGrid) else SourceGrid(matrix)
    n = source.index
    if not 3 <= n <= 8:
        raise ValueError("same-index design requires 3 to 8 primitive cells")
    cells, keys, masks, pairs = _catalogue(n)
    j = keys[source.numerators.tobytes()]
    distances, scale = _shortest(primitive, n, masks, len(cells))
    eligible = [i for i, k in enumerate(pairs) if k]
    if require is not None:
        m, den = require
        eligible = [i for i in eligible if SourceGrid(cells[i]).contains(m, den)]
        if not eligible:
            raise ValueError("no eligible cell at this index contains the requested point")
    best = max(eligible, key=lambda i: (distances[i], pairs[i]))
    before, after = distances[j], distances[best]
    grid = SourceGrid(cells[best])
    retained = sum(grid.contains(row, n) for row in source.numerators)
    return {
        "index": n,
        "sublattices": len(cells),
        "eligible": len(eligible),
        "matrix": [list(row) for row in cells[best]],
        "opposite_pairs": pairs[best],
        "retained_points": retained,
        "source_distance_angstrom": sqrt(before / scale**2),
        "distance_angstrom": sqrt(after / scale**2),
        "comparison": "equal"
        if before == after
        else ("longer" if after > before else "shorter"),
    }
