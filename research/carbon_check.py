"""Audit printed eigenvectors, phase convention and isotope mass weighting."""

import numpy as np
from carbon import AB, weighted
from dfpt import CASES, direct, read
from scipy.linalg import eigh


def check():
    count = 0
    residual = []
    flipped = []
    errors = []
    angle = []
    for case in CASES:
        files = read(case)
        for key in files:
            if not key.endswith(".dyn"):
                continue
            t, d = direct(files, key[:-4])
            rows = files[key].splitlines()
            start = [i for i, line in enumerate(rows) if "freq (" in line]
            if len(start) != 6:
                raise ValueError(f"{case}/{key}: incomplete eigenvectors")
            freq = np.array([float(rows[i].split("=")[1].split()[0]) for i in start])
            vectors = np.array(
                [
                    [
                        float(z)
                        for z in " ".join(rows[i + 1 : i + 3])
                        .replace("(", "")
                        .replace(")", "")
                        .split()
                    ]
                    for i in start
                ]
            )
            u = (vectors[:, ::2] + 1j * vectors[:, 1::2]).T
            for block, out in [(d, residual), (d.conj(), flipped)]:
                out.append(np.linalg.norm(block @ u - u * freq**2) / np.linalg.norm(d))
            # Direct generalized eigenproblem K u = lambda M u in physical displacements.
            mass = np.repeat(AB, 3)
            val, x = eigh(d * 12, np.diag(mass))
            lam, v = np.linalg.eigh(weighted(d))
            e = x * np.sqrt(mass[:, None])
            errors.append(abs(val - lam).max())
            if np.diff(val).min() < 1e-7:
                raise ValueError(f"{case}: use a multiplet comparison at {t}")
            angle.append(abs(1 - abs(np.diag(v.conj().T @ e))).max())
            count += 1
    print(
        f"{count} direct points, maximum printed-vector residual {max(residual):.4g}, "
        f"minimum with conjugated matrix {min(flipped):.4g}"
    )
    print(
        f"generalized eigenproblem, max error {max(errors):.4g} THz^2, "
        f"max overlap deficit {max(angle):.4g}"
    )
    if count != 58 or max(residual) > 1e-6 or max(errors) > 1e-8 or max(angle) > 1e-8:
        raise ArithmeticError("phase, coverage or mass weighting check failed")


if __name__ == "__main__":
    check()
