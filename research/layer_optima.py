"""Sharp extrema over ALL binary [100] layer sequences. See docs/layer-optima.md."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil

import numpy as np
from layer_nmr import SCALE, distance, kernel

RADIUS = 224
W = 10**12


@dataclass(frozen=True)
class Extremum:
    width: int
    direction: int  # minimize direction * angular difference
    memory: int
    penalty: int  # per bad window, scaled by W


UPPER = Extremum(2, -1, 10, W // 10)
LOWER = Extremum(5, 1, 16, 3 * W // 1000)


class Averaged:
    """Multiply the cosine kernel by (1 + cos q)/2, with outward errors."""

    def __init__(self, k):
        self.base = k
        a = k.coeff + (0, 0)
        self.coeff = ((2 * a[0] + a[1]) // 4, (2 * a[1] + 2 * a[0] + a[2]) // 4) + tuple(
            (2 * a[j] + a[j - 1] + a[j + 1]) // 4 for j in range(2, len(a) - 1)
        )
        self.radius = len(self.coeff) - 1

    def error(self, power):
        if power not in (0, 1):
            raise ValueError("only zeroth and first absolute moments supported")
        floor = Q(len(self.coeff) ** (power + 1), SCALE)
        return self.base.error(power) + power * self.base.error(0) + floor


def reduction(k, goal):
    """Integer lower bound on the signed gap. One branch per tail extremum."""
    n, r = goal.width, goal.memory
    if r < 2 * n or r > k.radius:
        raise ValueError("use 2n <= memory <= cutoff")
    b = [goal.direction * t * W // SCALE for t in k.coeff]
    e0 = ceil(W * k.error(0)) + len(b)
    e1 = ceil(W * k.error(1)) + sum(range(len(b)))
    # On a binary sequence |C[j]+C[j-n]| <= 1+C[n]. For the infinite
    # remainder, repeat until j%n and bound the residual by max |Delta C|.
    b[n] -= (e1 + n - 1) // n
    for j in range(len(b) - 1, r, -1):
        # |C[j]+2C[j-n]+C[j-2n]| <= 2(1+C[n]) by Cauchy-Schwarz.
        b[n] -= 2 * abs(b[j])
        b[j - n] -= 2 * b[j]
        b[j - 2 * n] -= b[j]
    for i in range(1, n):
        for sign in (-1, 1):
            branch = b[: r + 1]
            branch[i] += sign * e0
            yield branch


def edge_costs(b, goal):
    """Two possible appended spins per state. Unit is 1/(n*W)."""
    n, r = goal.width, goal.memory
    # Ensure all integer operations including the potential iterations fit.
    if (2 * sum(map(abs, b)) + goal.penalty) * n * 65 >= 2**63:
        raise OverflowError("bounds on relaxation iterates exceed int64")
    state = np.arange(1 << r, dtype=np.int64)
    same = np.zeros_like(state)
    changes = np.zeros_like(state)
    for j in range(1, r + 1):
        bit = state >> (j - 1) & 1
        same += b[j] * (1 - 2 * bit)
        if j < n:
            changes += bit ^ (state >> j & 1)
    target = sum((n - 2 * distance(j, n)) * b[j] for j in range(1, r + 1))
    # If the preceding n-1 change indicators sum to s, require s plus
    # the newest change to equal one in each n-bond window.
    return tuple(
        n * (1 - 2 * z) * same
        - target
        - n * goal.penalty * ((changes + ((state & 1) ^ z)) != 1)
        for z in (0, 1)
    )


def potential(cost):
    """Find an integral vertex potential, then check every edge against it."""
    count = len(cost[0])
    state = np.arange(count, dtype=np.int64)
    dest = ((2 * state) % count, (2 * state + 1) % count)
    v = np.zeros_like(state)
    for step in range(1, 65):
        update = np.minimum(v, np.minimum(cost[0] + v[dest[0]], cost[1] + v[dest[1]]))
        if np.array_equal(update, v):
            break
        v = update
    else:
        raise ArithmeticError("no potential certified")
    for a in (0, 1):
        if not np.all(v <= cost[a] + v[dest[a]]):
            raise ArithmeticError("invalid edge bound")
    return step


def certify(k, goal):
    return tuple(potential(edge_costs(b, goal)) for b in reduction(k, goal))


def gap_comparison(k):
    """Lower bound on the Bochi–Zhang threshold vs a competing cycle at memory 16."""
    tail = sum((j - 16) * abs(k.coeff[j]) for j in range(17, 25))
    threshold = 2 * (Q(tail, SCALE) - 8 * k.error(0))

    def corr(j, n):
        return 1 - Q(2 * distance(j, n), n)

    gap = sum(k.coeff[j] * (corr(j, 6) - corr(j, 5)) for j in range(1, 17)) / SCALE
    return threshold, gap + 2 * k.error(0)


def check():
    k = kernel(RADIUS)
    threshold, gap = gap_comparison(k)
    print("Memory 16, generic threshold >=", float(threshold), "cycle gap <=", float(gap))
    assert threshold > Q(".0654") and gap < Q(".0156")
    for goal in (LOWER, UPPER):
        print(f"width {goal.width}, {1 << goal.memory} vertices, penalty {goal.penalty / W}")
        for i, filtered in enumerate((k, Averaged(k), Averaged(Averaged(k)))):
            v = sum(
                a * (goal.width - 2 * distance(j, goal.width))
                for j, a in enumerate(filtered.coeff)
            )
            print("averages", i, "relaxations", certify(filtered, goal))
            print(f"{v / (goal.width * SCALE):.8f} ± {float(filtered.error(0)):.8f}")
        print("attained", k.stripe(goal.width))


if __name__ == "__main__":
    check()
