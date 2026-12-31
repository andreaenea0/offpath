"""Site-resolved Cartesian response, in real space or on a source grid."""

import numpy as np


def axial_vectors(blocks):
    """Axial vectors of real skew parts. Use D.imag for reciprocal blocks."""
    x = np.asarray(blocks)
    if x.shape[-2:] != (3, 3) or x.dtype.kind not in "iuf" or not np.isfinite(x).all():
        raise ValueError("expected finite real 3 by 3 blocks")
    x = np.asarray(x, dtype=float)
    a = (x - x.swapaxes(-1, -2)) / 2
    return a[..., [2, 0, 1], [1, 2, 0]]


def axial_report(blocks, *, floor=1e-12):
    """Summarise one site's sequence of real periodised image blocks.

    Include the origin. Each image appears exactly once, in any order.
    Use relative RMS errors on the skew part, with no error assigned
    when the signal fraction is at or below the requested floor.
    """
    x = np.asarray(blocks)
    if x.ndim != 3 or not len(x) or not np.isfinite(floor) or floor < 0:
        raise ValueError("expected an image sequence and a nonnegative finite floor")
    b = axial_vectors(x)
    s = np.linalg.svd(b, compute_uv=False)
    total, odd = np.linalg.norm(x.astype(float)), np.linalg.norm(s)
    fraction = np.sqrt(2.0) * odd / total if total else 0.0
    return {
        "skew_fraction": float(fraction),
        "one_axis_error": float(np.linalg.norm(s[1:]) / odd) if fraction > floor else None,
        "two_axis_error": float(np.linalg.norm(s[2:]) / odd) if fraction > floor else None,
    }


def site_audit(ph):
    """Audit fitted Phonopy same-site blocks with explicit reciprocity projection."""
    from .aliasing import SourceGrid, source_matrix

    p, fc = ph.primitive, ph.force_constants
    if fc is None:
        raise ValueError("missing force constants")
    grid = SourceGrid(source_matrix(ph))
    n = len(p)
    # Pair t and -t by their fractional coordinates in the supercell.
    pos = np.asarray(ph.supercell.scaled_positions)
    out = []
    for i, representative in enumerate(p.p2s_map):
        row = i if fc.shape[0] == n else representative
        images = np.flatnonzero(p.s2p_map == representative)
        raw = grid.index * (pos[images] - pos[representative])
        coords = np.rint(raw).astype(int) % grid.index
        index = {tuple(t): j for j, t in enumerate(coords)}
        if len(index) != grid.index or np.max(abs(raw - np.rint(raw))) > 1e-5:
            raise ValueError("inconsistent image translations")
        reverse = [index[tuple(-v % grid.index)] for v in coords]
        blocks = fc[row, images]
        partner = blocks[reverse].transpose(0, 2, 1)
        scale = np.linalg.norm(blocks)
        mismatch = np.linalg.norm(blocks - partner) / scale if scale else 0.0
        out.append(
            {
                "site": i,
                "element": p.symbols[i],
                "reciprocity_defect": float(mismatch),
                **axial_report((blocks + partner) / 2),
            }
        )
    return out


def circular_trace(frame):
    """Dimensionless local circular weights, traced over an orthonormal band frame.

    Input shape (3 * sites, bands). Traces are invariant under unitary changes
    of basis within the chosen subspace. Sum a whole degenerate multiplet.
    """
    e = np.asarray(frame, dtype=complex)
    if e.ndim != 2 or not e.size or len(e) % 3 or not np.isfinite(e).all():
        raise ValueError("expected a finite nonempty frame with three rows per site")
    if not np.allclose(e.conj().T @ e, np.eye(e.shape[1]), rtol=0, atol=1e-9):
        raise ValueError("expected orthonormal columns")
    u = e.reshape(-1, 3, e.shape[1])
    return 2 * axial_vectors((u @ u.conj().swapaxes(1, 2)).imag)
