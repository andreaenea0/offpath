"""Replay the exact instability witness and the separate matched CP2K experiments."""

from itertools import product

import numpy as np
from matched import CASES, SILICON, load_phonopy, readout
from stability import FILES

from offpath import from_phonopy
from offpath.diamond import SWAP, DiamondPlan
from offpath.mirrors import fold, response, witness
from offpath.stability import Hessian


def verify_twins():
    for path, order in [(False, 6), (True, 7)]:
        for n in range(1, order + 1):
            count = sum(any(fold(m, n, path=path)) for m in product(range(n), repeat=3))
            if bool(count) != (n == order):
                raise ArithmeticError("wrong minimum order")
        print("minimum order", order, "visible numerators", count)
        for tag, file in FILES.items():
            h = Hessian.from_model(from_phonopy(load_phonopy(file)))
            energy = witness(h, path=path)
            if energy >= 30:
                raise ArithmeticError("no unstable witness")
            print(tag, "energy before and after", float(energy), float(energy - 30))


def interpolate(mesh):
    """Match the 32-point interpolation to the primitive electronic mesh."""
    plan = DiamondPlan()
    raw = readout("diamond" + mesh)[111][0].reshape(-1, 6)
    d = plan.decode(raw)
    ph = load_phonopy(SILICON)
    mass = ph.primitive.masses[0]
    target = plan.to_phonopy(
        d * mass / ph.unit_conversion_factor**2,
        symbol="Si",
        lattice_constant=2 * ph.primitive.cell[0, 1],
        mass=mass,
    )
    model = from_phonopy(target)
    np.testing.assert_allclose(model.matrices(plan.target.points), d, rtol=0, atol=1e-10)
    return model


def measurement(name, multiple):
    data = readout(name, multiple=multiple)
    y = np.column_stack([data[j][0].ravel() for j in range(3)])
    # Inversion about the bond centre exchanges sites and sends q to -q.
    d = np.column_stack((y, y[SWAP].conj()))
    return y, (d + d.conj().T) / 2


def compare(name):
    mesh = name[-3:]
    model = interpolate(mesh)
    _, _, m, n, _ = CASES[name]
    rows = []
    for j in range(1, n // 2 + 1):
        q = j * np.asarray(m) / n
        ref = model.matrices(q)
        y, d = measurement(name, j)
        if j == 1:
            raw = np.column_stack((y, y[SWAP].conj()))
            print(name, "discarded anti-Hermitian norm", np.linalg.norm(raw - d, ord=2))
        residual = y - ref[:, :3]
        scalar = np.trace(residual[:3]).real / 3
        norm = np.linalg.norm
        error = norm(residual) / norm(y)
        remaining = norm(residual - scalar * np.eye(6, 3)) / norm(residual)
        measured, predicted = [np.linalg.eigvalsh(a)[0] for a in (d, ref)]
        row = (j, float(response(q)), error, scalar, remaining, predicted, measured)
        print(name, " ".join(f"{x:.9g}" for x in row))
        rows.append(row)
    return np.array(rows)


if __name__ == "__main__":
    verify_twins()
    print(
        "mesh j filter relative-error scalar-shift unexplained lambda-predicted lambda-measured"
    )
    for name in ("mirror864", "mirror256", "path864"):
        compare(name)
