"""A single sequence with optimal prefixes after two planes on seven supports."""

import csv
from pathlib import Path

from offpath import from_phonopy, load_phonopy
from offpath.sampling import SamplingPlan

DATA = Path(__file__).resolve().parents[1] / "data"
SEQUENCE = (
    (1, 3, 2, 6),
    (3, 2, 3, 6),
    (1, 1, 0, 4),
    (1, -2, 1, 6),
    (1, -1, 1, 6),
    (1, 2, -1, 6),
    (1, 2, 3, 6),
    (1, -1, -1, 4),
    (2, 2, 3, 6),
    (2, -2, 3, 6),
    (3, 3, 2, 6),
)
# Dimension after planes, lower bound on new inputs, residual at q4 alone.
COUNTS = {
    "149": (333, 11, 297),
    "23018": (792, 2, 180),
    "2951": (1440, 1, 0),
    "5229": (1476, 8, 1251),
    "567913": (180, 1, 30),
    "6340": (3024, 2, 144),
    "886": (702, 2, 408),
}


def screen():
    with (DATA / "sources.csv").open() as f:
        formulas = {r["mp_id"]: r["formula"] for r in csv.DictReader(f)}
    for i, expected in COUNTS.items():
        path = DATA / f"examples/{i}.yaml.xz"
        s = from_phonopy(load_phonopy(path)).crystal
        info = SamplingPlan(s, 8, [(2, 2, 1, 4)]).after_planes()
        p = info["planes"]
        need = p["additional_points_at_least"]
        left = info["planes_and_probes"]["dimension"]
        if (p["dimension"], need, left) != expected:
            raise ArithmeticError(f"plane counts changed for mp-{i}")
        plan = SamplingPlan(s, 8, SEQUENCE[:need])
        if plan.after_planes()["planes_and_probes"]["dimension"] != 0:
            raise ArithmeticError(f"prefix does not attain the lower bound for mp-{i}")
        print(i, formulas[i], p["dimension"], need, left, flush=True)


if __name__ == "__main__":
    screen()
