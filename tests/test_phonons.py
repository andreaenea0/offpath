import csv
import hashlib
from pathlib import Path

import numpy as np
import pytest

from offpath import from_phonopy, load_phonopy, path_scan, search
from offpath.cell import smallest_cell
from offpath.phonons import compare

DATA = Path(__file__).resolve().parents[1] / "data"
phonopy = pytest.importorskip("phonopy")
pytest.importorskip("seekpath")


@pytest.mark.parametrize("i", [6340, 2951, 23018, 149, 886, 5229, 567913])
def test_conversion_against_phonopy(i):
    f = DATA / f"examples/{i}.yaml.xz"
    with (DATA / "sources.csv").open() as stream:
        row = next(row for row in csv.DictReader(stream) if int(row["mp_id"]) == i)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == row["sha256"]
    p = load_phonopy(f)
    m = from_phonopy(p)
    q = np.random.default_rng(i).random((20, 3))
    assert compare(p, m, q) < 1e-8
    # Compare matrices, including phases. A conjugated eigenvector would give
    # the same spectrum but a different frozen wave.
    p.dynamical_matrix.run(q[1])
    phase = np.repeat(np.exp(2j * np.pi * (p.primitive.scaled_positions @ q[1])), 3)
    ref = p.dynamical_matrix.dynamical_matrix * p.unit_conversion_factor**2
    np.testing.assert_allclose(phase[:, None] * ref * phase.conj(), m.matrices(q[1]), atol=1e-8)


def test_full_force_constants():
    ph = phonopy.load(
        DATA / "examples/149.yaml.xz",
        is_nac=False,
        is_compact_fc=False,
        fc_calculator="traditional",
    )
    assert compare(ph, from_phonopy(ph), [[0.21, 0.2, -0.4]]) < 1e-8


def test_visible_model_change():
    p = phonopy.load(DATA / "examples/23018.yaml.xz", fc_calculator="traditional")
    with pytest.raises(ValueError, match="NAC"):
        from_phonopy(p)
    p.run_qpoints([[0.125, 0.125, -0.25]])
    assert p.qpoints.frequencies[0, 0] > -0.5
    p.nac_params = None
    m = from_phonopy(p)
    assert m.lowest([0.125, 0.125, -0.25]) < -0.25


@pytest.mark.parametrize("i,n", [(6340, 7), (2951, 8), (23018, 7)])
def test_end_to_end(i, n):
    m = from_phonopy(load_phonopy(DATA / f"examples/{i}.yaml.xz"))
    assert path_scan(m, 0.5).status == "no_sample_hit"
    assert search(m, 0.5, budget=2048).status == "witness"
    cell = smallest_cell(m, 0.5, max_index=n)
    assert cell.index == n
    assert cell.numerator == (1, 1, -2)
    assert cell.frequency_thz < -0.5
