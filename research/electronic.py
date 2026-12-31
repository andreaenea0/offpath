"""Compare Γ-only and common electronic sampling at the two CdGeO3 probes."""

import numpy as np
from matched import SITE, cell, electronic, readout
from prediction import ARCHIVE, HOLDOUT, POINT, axial, columns, mismatch

from offpath.quadrature import common_mesh


def measured(name):
    result = readout(name)
    block = np.column_stack([result[i][0][SITE] for i in range(3)])
    defects = np.array([result[i][1] for i in range(3)])
    return block, defects


def compare():
    mesh = common_mesh(cell("cd3"), cell("cd4"))
    assert len(mesh.weights) == 12 and all(a == b for a, b, _ in mesh.numerators)
    print("Primitive sampling", mesh)
    u, v = [], []
    for name, folder, p, n in [("cd3", ARCHIVE, (1, 1, 1), 3), ("cd4", HOLDOUT, POINT, 4)]:
        print(name, "cell", cell(name), "reduced electronic sampling", electronic(name))
        old, _ = columns(folder, p, n, 900)
        block, defects = measured(name)
        print("xyz sum defects", defects)
        print("Im D", block.imag)
        a = np.linalg.norm(block - block.conj().T) / np.linalg.norm(block)
        print("raw Hermiticity defect", a)
        u.append(axial(old))
        v.append(axial(block))
        # Central difference columns from two independent displacement directions.
        print("zy and -yz", block[2, 1].imag, -block[1, 2].imag)
        print("relative change in zy", block[2, 1].imag / old[2, 1].imag - 1)
    for label, rows in (("Gamma only", u), ("Matched", v)):
        a, b = rows
        ratio = 4 / (3 * np.sqrt(3))
        print(label, "axial vectors", a, b)
        print("zy after projection, predicted and measured", ratio * a[0], b[0])
        print("fractional discrepancy", b[0] / (ratio * a[0]) - 1)
        fixed, free = mismatch(a, b)
        print("relative error, prescribed and optimal profile", fixed, free)
        # Recheck the second singular value via the area of the parallelogram.
        left = np.linalg.norm(np.cross(a, b)) / np.linalg.norm(rows) ** 2
        np.testing.assert_allclose(left, free * np.sqrt(1 - free**2), rtol=1e-12)
    print(
        "relative change of stacked axial vectors",
        np.linalg.norm(np.subtract(u, v)) / np.linalg.norm(u),
    )


if __name__ == "__main__":
    compare()
