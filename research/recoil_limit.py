"""Exact aperture and indistinguishable-data checks."""

from itertools import product

import numpy as np
from flint import fmpz_mpoly_ctx

from offpath.recoil import compact


def identities():
    (a,) = fmpz_mpoly_ctx.get(("a",)).gens()
    # c = cn/cd, weights m=cd²/80 and w=a²/2. Clear all denominators.
    cn, cd = 5 * a, 4 * (2 - a)
    assert cd**2 == 16 * (2 - a) ** 2
    # The orbit has weight (2-a)^2/5 = cd^2/80.
    assert cn * cd + 20 * a**2 == 40 * a
    assert cn**2 + 15 * a**2 == 40 * a**2


def orbit(n, x):
    """Mean of exp(i n t) over reflections and quarter turns at sin²(2t)=x."""
    return np.where(n % 4 == 0, np.cos(n * np.arcsin(np.sqrt(x)) / 2), 0.0)


def laws(n, a):
    """Identical low-band data on the diagonal, with a different 12th harmonic."""
    if not 0 < a <= 0.5 or np.max(abs(n)) > 12:
        raise ValueError("use 0 < a <= 1/2 and diagonal orders through 12")
    m, w = (2 - a) ** 2 / 5, a**2 / 2
    c = 5 * a / (4 * (2 - a))
    # The two signed modulations of the uniform term differ only at order 13.
    return (orbit(n, 0) + orbit(n, a)) / 2, (1 - m - w) * orbit(n, 0) + m * orbit(n, c) + w * (
        n == 0
    )


def check():
    if not __debug__:
        raise RuntimeError("run without -O to retain validation")
    identities()
    r = compact()
    radius = np.sum(r.g**2, axis=1)
    assert radius[r.p != 0].max() == 43 and radius[r.v != 0].max() == 48
    grid = np.array([g for g in product(range(-6, 7), repeat=3) if sum(i * i for i in g) <= 48])
    for diagonal in [(1, a, b) for a, b in product((-1, 1), repeat=2)]:
        n = grid @ diagonal
        critical = abs(n) == 12
        assert np.all(abs(n) <= 12)
        np.testing.assert_array_equal(grid[critical], np.outer([-4, 4], diagonal))
        for a in (0.5, 0.125, 0.03125):
            baseline, alternatives = laws(n, a)
            np.testing.assert_allclose(
                baseline[~critical], alternatives[~critical], atol=1e-14, rtol=0
            )
            assert np.min(abs(baseline[critical] - alternatives[critical])) > 1e-6
    print(
        "Exact mixture identities OK. Only the matching 444 pair reaches each diagonal order 12."
    )


if __name__ == "__main__":
    check()
