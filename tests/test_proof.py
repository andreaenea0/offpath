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


def test_window_checks_both_ends_and_every_path_segment():
    from offpath.proof import verify_window

    # f² = .75 + cos(2πh). The first order is clear. Order two reaches −.5 THz.
    m = Model([[0, 0, 0], [1, 0, 0], [-1, 0, 0]], [[[0.75]], [[0.5]], [[0.5]]])
    path = [(("G", [0, 0, 0]), ("Y", [0, 0.5, 0]))]
    args = (m, path, (1, 0, 0), 2)
    result = verify_window(*args, 0.10, 0.49)
    assert result["status"] == "certified"
    assert result["minimum"]["points"] == 1
    assert result["path"]["threshold_thz"] < 0.10
    assert result["upper_bound_thz"] > 0.49
    assert verify_window(*args, 0.1, 0.50)["status"] == "unresolved"
    assert verify_window(*args, 0.1, 0.49, max_boxes=0)["status"] == "unresolved"
    path.append((("G", [0, 0, 0]), ("X", [0.5, 0, 0])))
    assert verify_window(*args, 0.1, 0.49)["status"] == "unresolved"


def test_window_must_exclude_smaller_orders():
    from offpath.proof import verify_window

    m = Model([[0, 0, 0]], [[[-1]]])
    path = [(("G", [0, 0, 0]), ("X", [0.5, 0, 0]))]
    result = verify_window(m, path, (1, 0, 0), 2, 0.2, 0.3)
    assert result["upper_witness"] and result["minimum"]["status"] == "unresolved"
    assert result["status"] == "unresolved"


@pytest.mark.parametrize(
    "bounds", [(0, 0.3), (-1, 0.2), (0.3, 0.2), (0.1, np.inf), (0.1, np.nan)]
)
def test_bad_windows(bounds):
    from offpath.proof import verify_window

    with pytest.raises(ValueError):
        verify_window(square(), [], (1, 1, 1), 2, *bounds)
