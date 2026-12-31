"""Enclose deterministic correlation leakage at the preselected carbon wavevector."""

from carbon import BASIS, CASES, field
from flint import arb, ctx
from isotope_order import Q


def enclose(m):
    """Ratios are for ideal 12 / 13.00335483507 masses, with no mass uncertainty."""
    # The cell fraction Q = (23,15,8)/32 is exact in binary arithmetic.
    if (
        not (Q * 32 == [23, 15, 8]).all()
        or not (BASIS * 2 == [[0, 1, 1], [1, 0, 1], [1, 1, 0]]).all()
    ):
        raise ValueError("this bound is specific to q*")
    with ctx.workprec(128):
        rho = arb(12) / arb("13.00335483507")
        terms = []
        for t, h in zip(m.r, m.c, strict=True):
            if not (h[:3, :3] == h[3:, 3:].T).all():
                raise ValueError("inversion mismatch")
            phase = arb(int(t @ [23, 15, 8])) / 16
            b = (arb(float(h[0, 2])) - arb(float(h[2, 0]))) * phase.sin_pi()
            terms.append(b)
        g = sum(terms)
        if not g < 0:
            raise ArithmeticError("unresolved or reversed calibration")
        condition = sum(abs(v) for v in terms) / abs(g)

        def bound(beta):
            return condition * (1 - beta) / (2 * (1 + beta))

        return g, condition, bound(rho.sqrt()), bound(rho)


if __name__ == "__main__":
    for name in CASES:
        g, kappa, angular, displacement = enclose(field(name))
        print(
            f"{name:6s} g={float(g):+.6f}  kappa={float(kappa):.7f}  "
            f"angular={float(angular):.8f}  displacement={float(displacement):.8f}"
        )
        if not (angular < arb("0.01181") and displacement < arb("0.02361")):
            raise ArithmeticError("could not prove the uniform bound")
