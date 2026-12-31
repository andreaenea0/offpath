import csv
import json
import sys
from pathlib import Path

import pytest

from offpath.cli import main


def test_output(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["offpath", "square", "--budget", "1"])
    main()
    info = json.loads(capsys.readouterr().out)
    assert info["path"]["status"] == "no_sample_hit"
    assert info["search"]["status"] == "unresolved"


def test_explicit_scope(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["offpath", "phonopy_params.yaml"])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 2
    assert "--short-range" in capsys.readouterr().err


def test_atlas_counts():
    data = Path(__file__).resolve().parents[1] / "data"
    with (data / "screen.csv").open() as stream:
        all_rows = list(csv.DictReader(stream))
    assert len({r["mp_id"] for r in all_rows}) == 172
    rows = [r for r in all_rows if r["points_path"]]
    grid = [r for r in rows if float(r["grid_thz"]) < -0.5 <= float(r["path_thz"])]
    corrected = [r for r in grid if r["grid_nac_thz"]]
    assert len(rows) == 149
    assert len(grid) == 6
    assert len(corrected) == 4
    assert all(
        min(float(r["grid_nac_thz"]), float(r["path_nac_thz"])) >= -0.5 for r in corrected
    )
    assert sum(float(r["path_thz"]) < -0.5 <= float(r["grid_thz"]) for r in rows) == 3


def test_reproduction_from_site_data():
    root = Path(__file__).resolve().parents[1]
    atlas = json.loads(
        (root / "docs/atlas.js")
        .read_text()
        .removeprefix("const atlas = ")
        .strip()
        .removesuffix(";")
    )
    assert len(atlas["rows"]) == 149
    for case in atlas["cases"]:
        record = json.loads((root / f"data/proofs/{case['mp']}.json").read_text())
        assert case["q"] == record["numerator"] and case["n"] == record["index"]
        assert case["frequency"] == pytest.approx(record["frequency_thz"], abs=1e-6)
        assert len(case["atoms"]) == len(case["sites"]) == len(case["offset"])
        assert len(case["faces"]) > 0


def test_interactive_cut_matches_archived_model():
    import numpy as np

    from offpath import Model
    from offpath.aliasing import PathLift

    root = Path(__file__).resolve().parents[1]
    section = json.loads(
        (root / "docs/section.js")
        .read_text()
        .strip()
        .removeprefix("const sectionData = ")
        .removesuffix(";")
    )
    t, lam, g = np.array(section["points"]).T
    q = t[:, None] * [1, 1, -2]
    with np.load(root / "data/proofs/6340.npz", allow_pickle=False) as ar:
        model = Model(ar["r"], ar["c"])
    np.testing.assert_allclose(lam, model.lowest(q), atol=2e-10)
    lift = PathLift([[0, 0, 2], [1, 1, 0], [1, 0, 1], [0, 1, 1]], [1, 1, -2], 7)
    np.testing.assert_allclose(g, lift.gain(q), atol=2e-10)
    seven, eight = section["seven"], section["eight"]
    assert t[seven] == pytest.approx(1 / 7) and t[eight] == pytest.approx(1 / 8)
    assert lam[seven] + 0.658436 * g[seven] < -0.25 < lam[seven] + 0.658437 * g[seven]
    assert lam[eight] + 0.8 * g[eight] < -0.25
