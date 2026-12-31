"""Sensitivity to a shared force offset in single-atom finite displacements."""

import numpy as np

from .model import signed_frequency
from .phonons import from_phonopy


def pair_centers(displacements, forces):
    """Match exact +u and −u on the same atom, using each observation at most once."""
    u = np.asarray(displacements, float)
    f = np.asarray(forces, float)
    if (
        u.ndim != 2
        or u.shape[1] != 4
        or f.ndim != 3
        or f.shape[0] != len(u)
        or f.shape[2] != 3
        or not np.isfinite(u).all()
        or not np.isfinite(f).all()
        or np.any(u[:, 0] % 1)
        or np.any(u[:, 0] < 0)
        or np.any(u[:, 0] >= f.shape[1])
        or np.any(~u[:, 1:].any(axis=1))
    ):
        raise ValueError("invalid single-atom displacements or forces")
    remaining = {}
    pairs = []
    for j, (site, *xyz) in enumerate(u):
        key = (site, *xyz)
        opposite = (site, *(-x for x in xyz))
        if remaining.get(opposite):
            pairs.append((remaining[opposite].pop(), j))
        else:
            remaining.setdefault(key, []).append(j)
    indices = np.asarray(pairs, dtype=int).reshape(-1, 2)
    a, b = indices.T
    return indices, (f[a] + f[b]) / 2, (f[a] - f[b]) / 2


def offset_test(source, q, *, calculator="traditional", jackknife=False):
    """Re-fit the same dataset before and after a *hypothetical* common subtraction.

    The centering estimate can include anharmonic terms. It must not be used as
    a substitute for an undisplaced force calculation. No input file is changed.
    """
    import phonopy

    q = np.asarray(q, dtype=float)
    if q.shape != (3,) or not np.isfinite(q).all():
        raise ValueError("expected one finite primitive wavevector")
    if calculator not in ("traditional", "symfc"):
        raise ValueError("unknown fitting method")
    ph = phonopy.load(source, is_nac=False, produce_fc=False)
    if ph.force_constants is not None:
        return {"status": "supplied_force_constants"}
    if (
        not ph.dataset
        or "first_atoms" not in ph.dataset
        or any("forces" not in a for a in ph.dataset["first_atoms"])
    ):
        return {"status": "missing_single_atom_data"}
    f = np.array(ph.forces, copy=True)
    pairs, even, odd = pair_centers(ph.displacements, f)
    info = {
        "fit": calculator,
        "q": q.tolist(),
        "pairs": pairs.tolist(),
        "displacements": len(f),
    }
    if not len(pairs) or np.linalg.norm(odd) == 0:
        return dict(**info, status="insufficient_pairs")

    def fit(offset):
        ph.forces = f - offset
        ph.produce_force_constants(
            fc_calculator=calculator, calculate_full_force_constants=False
        )
        ph.symmetrize_force_constants()
        model = from_phonopy(ph)
        return float(signed_frequency(model.lowest(q)))

    center = even.mean(axis=0)
    info.update(
        status="sensitivity_only",
        even_to_odd=float(np.linalg.norm(even) / np.linalg.norm(odd)),
        offset_rms_ev_per_angstrom=float(np.sqrt(np.mean(center**2))),
        raw_thz=fit(0),
        recentered_thz=fit(center),
    )
    if len(pairs) > 1:
        estimates = (len(pairs) * center - even) / (len(pairs) - 1)
        if np.linalg.norm(even) > 0:
            info["held_out_relative_error"] = float(
                np.linalg.norm(even - estimates) / np.linalg.norm(even)
            )
        if jackknife:
            info["omit_one_center_thz"] = [fit(x) for x in estimates]
    return info
