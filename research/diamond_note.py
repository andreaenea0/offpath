"""Build technical note 04 from the silicon measurements and the design figure."""

import numpy as np
from matched import readout
from silicon import ID, PLAN, W, odd, reduced, reference, relative, third_test
from typeset import DOCS, GREEN, INK, REPO, H, L, R, document


def report():
    title = "Minimum phonon supercells for the diamond structure"
    c, label, rule, block, heading, page, table = document("diamond.pdf", title, 4)
    reference_field = reference()
    fields = [reduced("diamond" + suffix) for suffix in ("", "256", "864")]
    column = fields[0][:, :, 2]
    control = column.copy()
    control[:, :3] = control[:, :3].real
    raw = readout("full")[2][0].reshape(-1, 6)
    held = np.ones(32, dtype=bool)
    held[PLAN.measured] = False
    err = 100 * relative(column[held], raw[held])
    ablated = 100 * relative(control[held], raw[held])
    prediction, measured = third_test()
    err3 = 100 * relative(prediction, measured)

    def titleline(number, text):
        page(number)
        label(L, 89, text, "Text", 24.3, INK)

    def link(y, path, text):
        label(L, y, text, "Sans", 9.0, GREEN)
        c.linkURL(f"{REPO}/blob/main/{path}", (L, H - y - 3, R, H - y + 10))

    titleline(1, "Minimum phonon supercells for diamond crystals")
    block(
        105,
        "<i>One atom, two force evaluations and an exact volume bound for every cubic repeat</i>",
        14.3,
        18,
    )
    block(
        142,
        """An <i>n</i> × <i>n</i> × <i>n</i> repeat of the conventional diamond cell targets
        4<i>n</i>³ primitive phonon wavevectors. We ask for the smallest single periodic
        supercell that determines every entry of every complex dynamical matrix on this
        grid. For repeats divisible by three, the minimum is <b>one third</b> of the atoms.
        For every other repeat it is <b>one half</b>. One central difference attains either
        bound. A displacement direction chosen for the cell minimises the condition number
        over single-site probes.""",
    )
    c.drawImage(
        str(DOCS / "figures/diamond.png"),
        L - 4,
        H - 422,
        width=R - L + 8,
        height=(R - L + 8) / 3,
        preserveAspectRatio=True,
    )
    block(
        434,
        f"""<b>Figure 1.</b> <b>a</b> The 32-atom prism inside the 64-atom silicon cube.
        <b>b</b> One half of the 32 primitive points are sampled. The others are recovered
        by crystal symmetry. <b>c</b> For each missing pair ±<i>q</i>, compare one predicted
        force column with a separate 64-atom run. The aggregate error is <b>{err:.4f}%</b>.
        Zeroing the imaginary same-site blocks increases it to {ablated:.2f}%. On three pairs
        the markers coincide.""",
        10.7,
        13.4,
    )
    table(
        542,
        ["Cubic repeat", "Matrices", "Full atoms", "Minimum atoms", "Condition no."],
        [
            ["2 × 2 × 2", "32", "64", "32", "√3"],
            ["3 × 3 × 3", "108", "216", "72", "√6"],
            ["4 × 4 × 4", "256", "512", "256", "√3"],
            ["6 × 6 × 6", "864", "1,728", "576", "√6"],
        ],
        [L, 231, 329, 449, R],
    )
    heading(656, "Scope of the result")
    block(
        668,
        """Assume ideal diamond symmetry, equal masses, real harmonic force constants
        and transpose reciprocity. The proof allows the acoustic sum rule and needs no
        range cutoff. It treats exact derivatives. The tests below use finite displacements
        in silicon. An ordinary full cell can also use one symmetry-inequivalent displacement.
        The gain is in volume. More electronic k points per cell can be required and no timing
        ratio is implied.""",
    )
    link(
        776,
        "docs/diamond.md",
        "Implementation, proof and reproducible calculations    /    github.com/andreaenea0/offpath",
    )
    c.showPage()

    titleline(2, "Why a smaller periodic cell must fail")
    block(
        110,
        """Use conventional reciprocal coordinates <i>t</i> = (<i>x, y, z</i>) in units
        2π/(<i>na</i>), where <i>a</i> is the lattice parameter. The fcc primitive rows are
        (<i>a</i>/2)<i>F</i>, where <i>F</i> has zero diagonal and ones elsewhere.
        The primitive reduced coordinates are <i>q</i> = <i>Ft</i>/(2<i>n</i>). Two integer
        labels agree if their difference is <i>n</i> times a triple of equal parity. There
        are 4<i>n</i>³ classes in the target group <i>G</i>. A star consists of signed
        permutations modulo these periods.""",
    )
    heading(230, "1     A necessary covering condition")
    block(
        244,
        """A periodic cell with <i>m</i> primitive units sees only its dual subgroup
        <i>K</i> of order <i>m</i>. Its intersection <i>H</i> with <i>G</i> must meet every
        target star. Otherwise add the identity matrix on a missed star and zero elsewhere
        on a common finite grid containing both groups and their cubic images.
        Fourier inversion gives a real even trigonometric polynomial times the identity.
        It obeys all the symmetries, vanishes at Γ and changes no observable in the chosen
        cell. This obstruction survives arbitrarily many displacements.""",
    )
    block(
        352,
        """Lift <i>H</i> to a sublattice of the integer triples. Its index is [<i>G</i> : <i>H</i>].
        Any superlattice containing that lift must still meet all signed-permutation orbits.
        We classify the possible finite quotients by ruling out three obstructions.""",
    )
    heading(424, "2     Only quotients of order one, two or three survive")
    block(
        438,
        """<b>Prime order.</b> The kernel of a nonzero linear form modulo a prime <i>p</i>
        must meet each orbit. Three nonzero coefficients miss (1, 0, 0). One misses (1, 1, 1).
        For two, (1, 1, 1) forces equality up to sign. If <i>p</i> ≥ 5, (0, 1, 2) has three
        distinct unsigned residues. Only equalities of a coordinate pair up to sign at
        2 or 3 survive.""",
    )
    block(
        521,
        """<b>Independent constraints.</b> Two distinct surviving conditions at the same prime
        miss (1, 1, 0). For primes 2 and 3 together, prescribe a unique odd entry. It must
        occupy the axis outside the parity pair. Give that entry the unique nonzero residue
        modulo three if this axis is in the comparison at three. Otherwise give a single even
        entry that residue. The Chinese remainder theorem realises this obstruction.""",
    )
    block(
        619,
        """<b>Cyclic order <i>p</i>².</b> The normal reduces to (1, −1, 0) modulo <i>p</i>,
        up to units, signs and order. The orbit of (0, 0, 1) forces its last entry to vanish
        modulo <i>p</i>². The unit in (<i>p</i>, 0, 1) must then occupy that axis, leaving one
        nonzero multiple of <i>p</i> in the form. This orbit is missed.""",
    )
    block(
        703,
        """Every composite finite abelian quotient admits one of these excluded quotients.
        The order-three condition respects the periods only when three divides <i>n</i>.
        Since <i>m</i> ≥ |<i>H</i>|, the lower bounds follow. This includes cells with
        sampled points outside the target grid.""",
    )
    c.showPage()

    titleline(3, "The inverse and its sharp condition number")
    heading(119, "3     A complete set of directions from a single displacement")
    block(
        134,
        """Use one of the following subgroups. The three cell vectors are in conventional
        units of <i>na</i>. The last column gives the Cartesian direction before normalisation.""",
    )
    table(
        198,
        ["Repeat", "Retained labels", "Supercell rows", "Direction"],
        [
            ["3 ∤ n", "x = z mod 2", "(0,1,0)   (1,0,1)/2   (1,0,−1)/2", "(1,1,1)"],
            ["3 | n", "x = y mod 3", "(1,−1,0)/3   (1,2,0)/3   (0,0,1)", "(√2,0,1)"],
        ],
        [L, 224, 432, R],
    )
    block(
        265,
        """Two of three labels always agree in parity or, modulo three, up to sign.
        The 24 signed permutations <i>O</i> with sign product +1 suffice to put this pair in
        the desired slots. They preserve site A at the origin. Site B at <i>a</i>(1,1,1)/4
        acquires an integer primitive translation <i>s</i>. A column measured at <i>q</i>
        transforms to <i>q′</i> = <i>FOF</i><super>−1</super><i>q</i> by the block rotation""",
    )
    block(
        350,
        """<i>U</i>(<i>q′</i>) = diag(<i>O</i>, exp(−2π<i>i q′</i> · <i>s</i>) <i>O</i>).""",
        15.0,
        18,
    )
    block(
        385,
        """At each target collect the <i>c</i> operations taking a measured point to it.
        For unit displacement <i>d</i> the outer products of <i>Od</i> sum to
        (<i>c</i>/3)<i>I</i>. Indeed, parity is unchanged by double sign flips, which remove the
        cross terms. For the other design, reverse the first two axes jointly and exchange
        them. These operations remove the cross terms and equalise all diagonal entries
        for the chosen lengths. The contributing operations are unions of cosets of these
        preserving subgroups.""",
    )
    block(
        497,
        """Multiply each rotated six-vector by the row (<i>Od</i>)<super>T</super>.
        Sum and scale by 3/<i>c</i> to obtain the first three columns. Inversion through the
        bond midpoint and time reversal give the last three by complex conjugating and
        swapping the two site rows. This step requires equivalent sublattices.""",
    )
    heading(588, "4     Norms of the full field and of the measured Fourier columns")
    block(
        603,
        """For a star of measured fraction <i>f</i> = <i>c</i>/24, the squared column norm
        summed over measured points is <b><i>f</i>/6</b> times the full squared Frobenius
        norm on that star. The factor follows from the outer-product identity and the two
        equal column-block norms. The minimum <i>f</i> is 1/3 for mixed parity and 1/6
        for two nonzero and one zero residue modulo three. In the latter case the two
        nonzero entries must be paired and their signs must agree.""",
    )
    block(
        708,
        """A scalar identity perturbation on a least-covered star attains the small gain
        for any direction. The optical projector at Γ attains the largest gain with
        <i>f</i> = 1. All minimum cells are related by cubic symmetry, so the resulting
        condition numbers √3 and √6 are optimal among one-site, one-direction designs.""",
    )
    c.showPage()

    titleline(4, "A force test at the least sampled orbit")
    heading(118, "5     A complete matrix held out of the 72-atom calculation")
    block(
        132,
        f"""We displaced site A in a 72-atom cell in the direction (√2, 0, 1)/√3 and
        reconstructed all 108 matrices. The point (1, 2, 1)/3 in primitive coordinates has
        conventional label (2, 0, 2). It is absent and only one sixth of its star is measured.
        In a separate six-atom cell we displaced both sites along all three axes for twelve
        force calculations. Comparing every complex entry against these six raw columns gives
        a relative Frobenius error of <b>{err3:.4f}%</b>. No parameters were fitted to them.""",
    )

    def spectrum(matrix):
        return [f"{v:.4f}" for v in np.sqrt(np.linalg.eigvalsh((matrix + matrix.conj().T) / 2))]

    table(
        253,
        ["Frequencies (THz)", "1", "2", "3", "4", "5", "6"],
        [["From 72 atoms", *spectrum(prediction)], ["Direct", *spectrum(measured)]],
        [L, *np.linspace(227, R, 6)],
    )
    block(
        322,
        """Only for the spectrum do we project the direct matrix onto its Hermitian part.
        Both cells use the same 108 primitive electronic points. The held-out wavevector,
        displacement directions and comparisons were committed before the new runs.""",
        11.2,
        14.5,
    )
    heading(391, "6     A small reconstruction error can coexist with a large electronic error")
    rows = []
    for k, field in zip((32, 256, 864), fields, strict=True):
        frequency = np.sqrt(np.linalg.eigvalsh(field[ID[W]])[2])
        rows.append(
            [
                str(k),
                f"{frequency:.5f}",
                f"{100 * relative(field, reference_field):.3f}%",
                f"{100 * relative(odd(field), odd(reference_field)):.3f}%",
            ]
        )
    table(
        426,
        ["Primitive k", "W doublet (THz)", "Full matrix error", "Local imaginary error"],
        rows,
        [L, 251, 383, R],
    )
    block(
        514,
        """Here we return to the 32-point phonon grid and vary only the electronic
        quadrature. Errors are relative to the NIMS Si force model, whose middle W doublet
        is at 10.48037 THz. The final refinement changes the matrices by 0.190% of their
        preceding norm but the imaginary same-site blocks by 2.156%. The cross-code
        differences include basis, pseudopotential and discretisation effects. These
        increments cannot bound the remaining error.""",
    )
    rule(625)
    block(
        643,
        """<b>Methods.</b> CP2K 2025.1, PBE, DZVP-MOLOPT-SR-GTH, GTH-PBE-q4, grid cutoffs
        900 and 40 Ry, ±0.010 Å, no relaxation. Reference geometry and forces from
        A. Togo, NIMS MDR phonon database, mp-149 (CC BY 4.0).""",
        10.8,
        13.7,
    )
    block(
        698,
        """<b>Context.</b> Lloyd-Williams and Monserrat, Phys. Rev. B 92, 184301 (2015).
        Fu et al., Phys. Rev. B 100, 014303 (2019). Bandi and Marianetti, Phys. Rev. B 107,
        174302 (2023). Thomsen, arXiv:2611.34638 (2026). This research note has not been
        peer reviewed.""",
        10.8,
        13.7,
    )
    link(
        766,
        "docs/silicon.md",
        "Experimental details, protocols, raw forces and scripts    /    docs/silicon.md",
    )
    c.showPage()
    c.save()


if __name__ == "__main__":
    report()
