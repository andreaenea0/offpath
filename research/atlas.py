"""Generate all browser geometry from the published models and screen."""

import csv
import json
from pathlib import Path

import numpy as np
from skimage.measure import marching_cubes

from offpath import Model, from_phonopy, load_phonopy
from offpath.cell import freeze

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def surface(m, n=40):
    """The central reciprocal period, with inversion used only for the display grid."""
    coords = np.linspace(-0.5, 0.5, n + 1)
    points = np.array(np.meshgrid(coords, coords, coords, indexing="ij")).reshape(3, -1).T
    values = m.lowest(points[: len(points) // 2 + 1])
    volume = np.r_[values, values[-2::-1]].reshape((n + 1,) * 3)
    v, f, _, _ = marching_cubes(volume, -0.25, allow_degenerate=False)
    return {"vertices": (v.astype(float) / n - 0.5).round(6).tolist(), "faces": f.tolist()}


def case(i):
    rec = json.loads((DATA / "proofs" / f"{i}.json").read_text())
    with np.load(DATA / "proofs" / f"{i}.npz") as a:
        model = Model(a["r"], a["c"])
    ph = load_phonopy(DATA / "examples" / f"{i}.yaml.xz")
    crystal = from_phonopy(ph)
    m, n = rec["numerator"], rec["index"]
    frozen = freeze(crystal, m, n)
    # Grid points are in fractional primitive reciprocal coordinates.
    paths = [[np.round(x, 7).tolist() for label, x in segment] for segment in rec["path"]]
    result = dict(
        mp=i,
        paths=paths,
        n=n,
        q=m,
        frequency=round(frozen.frequency_thz, 6),
        cell=frozen.lattice.round(8).tolist(),
        atoms=frozen.symbols,
        sites=frozen.sites.round(8).tolist(),
        offset=frozen.displacement.round(8).tolist(),
        **surface(model),
    )
    print(i, len(result["faces"]), flush=True)
    return result


if __name__ == "__main__":
    with (DATA / "sources.csv").open() as f:
        sources = {s["mp_id"]: s for s in csv.DictReader(f)}
    rows = []
    with (DATA / "screen.csv").open() as f:
        for row in csv.DictReader(f):
            if row["points_path"]:
                item = sources[row["mp_id"]]
                rows.append(
                    [
                        int(row["mp_id"]),
                        item["formula"],
                        item["space_group"],
                        item["mdr"],
                        *[
                            float(row[k]) if row[k] else None
                            for k in (
                                "path_thz",
                                "grid_thz",
                                "path_nac_thz",
                                "grid_nac_thz",
                                "h",
                                "k",
                                "l",
                            )
                        ],
                    ]
                )
    dataset = {"cases": [case(i) for i in [6340, 2951, 23018]], "rows": rows}
    (ROOT / "docs/atlas.js").write_text(
        "const atlas = " + json.dumps(dataset, separators=(",", ":")) + ";\n"
    )
