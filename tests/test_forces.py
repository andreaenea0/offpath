import json
import sys
from pathlib import Path

import numpy as np
import pytest

from offpath.cli import main
from offpath.forces import offset_test, pair_centers

EXAMPLES = Path(__file__).resolve().parents[1] / "data/examples"


def test_disjoint_pairs_and_odd_response():
    u = [[0, 1, 0, 0], [1, -1, 0, 0], [0, -1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]
    f = np.arange(30).reshape(5, 2, 3)
    pairs, even, odd = pair_centers(u, f)
    assert pairs.tolist() == [[0, 2]]
    np.testing.assert_array_equal(even[0] + odd[0], f[0])
    np.testing.assert_array_equal(even[0] - odd[0], f[2])
    np.testing.assert_array_equal(pair_centers(u, f + 123)[2], odd)


@pytest.mark.parametrize("d", [[-1, 1, 0, 0], [0, 0, 0, 0], [0, np.nan, 0, 0], [0.2, 1, 1, 1]])
def test_invalid_displacement(d):
    with pytest.raises(ValueError):
        pair_centers([d], np.ones((1, 2, 3)))


def test_insufficient_data():
    pytest.importorskip("phonopy")
    r = offset_test(EXAMPLES / "149.yaml.xz", [0, 0, 0])
    assert r["status"] == "insufficient_pairs" and "recentered_thz" not in r


def test_pinned_mode_is_sensitive_to_fitting(monkeypatch, capsys, tmp_path):
    for package in ["phonopy", "seekpath", "flint"]:
        pytest.importorskip(package)
    out = tmp_path / "case"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "offpath",
            str(EXAMPLES / "567913.yaml.xz"),
            "--threshold",
            "1.5",
            "--short-range",
            "--cell",
            str(out),
            "--budget",
            "8",
            "--prove-grid",
            "--audit-forces",
        ],
    )
    main()
    record = json.loads(capsys.readouterr().out)
    assert record == json.loads((out / "mode.json").read_text())
    assert record["source"]["grid_status"] == "forced_hit"
    assert record["source"]["point"]["pinned"]
    assert record["forces"]["raw_thz"] == pytest.approx(
        record["cell"]["frequency_thz"], abs=1e-8
    )
    assert record["forces"]["recentered_thz"] > 0
    assert len(record["forces"]["pairs"]) == 6
