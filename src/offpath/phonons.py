"""Conversion from Phonopy's atom-position phase convention to a periodic gauge."""

import numpy as np

from .model import Crystal, Model


def from_phonopy(ph):
    """Convert a *short-range* Phonopy model. Supports compact and full FCs."""
    if ph.calculator not in (None, "vasp"):
        raise ValueError("the crystal export supports VASP units only")
    if ph.nac_params is not None:
        raise ValueError("long-range NAC is outside the finite model. Load with is_nac=False")
    p, fc = ph.primitive, ph.force_constants
    if fc is None:
        raise ValueError("no force constants or usable displacements")
    svecs, multi = p.get_smallest_vectors()
    if multi.ndim == 2:
        from phonopy.structure.cells import sparse_to_dense_svecs

        svecs, multi = sparse_to_dense_svecs(svecs, multi)
    sites = p.scaled_positions
    n = len(sites)
    m = np.asarray(p.masses)
    blocks = {}
    for i, representative in enumerate(p.p2s_map):
        row = i if fc.shape[0] == n else representative
        for k, image in enumerate(p.s2p_map):
            j = p.p2p_map[image]
            count, offset = multi[k, i]
            delta = svecs[offset : offset + count] + sites[i] - sites[j]
            lattice = np.rint(delta)
            if np.max(abs(lattice - delta)) > 1e-6:
                raise ValueError("inconsistent primitive coordinates")
            block = fc[row, k] * (ph.unit_conversion_factor**2 / (count * np.sqrt(m[i] * m[j])))
            for r in map(tuple, lattice.astype(int)):
                if r not in blocks:
                    blocks[r] = np.zeros((3 * n, 3 * n))
                blocks[r][3 * i : 3 * i + 3, 3 * j : 3 * j + 3] += block
    keys = sorted(blocks)
    # Match the Hermitian projection in Phonopy, including the zero translation.
    coefficients = [(blocks[r] + blocks[tuple(-np.array(r))].T) * 0.5 for r in keys]
    return Model(keys, coefficients, Crystal(p.cell, sites, m, tuple(p.symbols)))


def load_phonopy(path):
    """Use a self-contained VASP phonopy_params YAML, explicitly excluding NAC."""
    import phonopy

    return phonopy.load(path, is_nac=False, symmetrize_fc=True, fc_calculator="traditional")


def compare(ph, model, q):
    """Largest absolute discrepancy in THz² over every branch of an independent run."""
    ph.run_qpoints(np.array(q, dtype=float))
    f = ph.qpoints.frequencies
    return float(np.max(np.abs(f * np.abs(f) - model.spectrum(q))))
