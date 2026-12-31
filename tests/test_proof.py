import json
from pathlib import Path

import numpy as np
import pytest

from offpath import Model, square, symmetry_path

pytest.importorskip("flint")
from offpath.proof import certify, verify_minimum, verify_witness


def test_interval_controls():
    m = square()
    assert certify(m, 0, path=symmetry_path(m))["status"] == "certified"
    assert certify(square(False), 0)["status"] == "certified"
    assert certify(m, 0.1)["status"] == "unresolved"
    assert verify_witness(m, [2, 1], 0.35, 6)
    assert not verify_witness(m, [2, 1], 0.36, 6)


def test_exact_threshold_not_a_witness():
    m = Model([[0]], [[[-0.25]]])
    assert not verify_witness(m, [0], 0.5)
    assert certify(m, 0.5, max_boxes=10)["status"] == "unresolved"
    assert verify_witness(m, [0], np.nextafter(0.5, 0))
    assert certify(m, np.nextafter(0.5, 1))["status"] == "certified"


def test_repeated_and_crossing_modes():
    a = np.diag([0.25, -0.25])
    m = Model([[-1], [0], [1]], [a, np.eye(2), a])
    assert certify(m, 0.1)["status"] == "certified"
    assert certify(m, 0.1, max_boxes=1)["status"] == "unresolved"


def test_cell_minimality_can_fail():
    m = Model([[0, 0, 0]], [[[-1]]])
    assert verify_minimum(m, (1, 0, 0), 2, 0.5)["status"] == "unresolved"
    assert verify_minimum(m, (0, 0, 0), 1, 0.5)["status"] == "certified"


@pytest.mark.parametrize("i", [6340, 2951, 23018])
def test_frozen_witness(i):
    data = Path(__file__).resolve().parents[1] / "data/proofs"
    r = json.loads((data / f"{i}.json").read_text())
    with np.load(data / f"{i}.npz") as arrays:
        m = Model(arrays["r"], arrays["c"])
    assert verify_witness(m, r["numerator"], 0.5, r["index"])
    assert verify_witness(m, [1, 1, -2], 0.5, 8)
