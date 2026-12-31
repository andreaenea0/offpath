"""Build the three-page report from the archived calculations and the design plate."""

from pathlib import Path

import numpy as np
from matplotlib import get_data_path
from prediction import ARCHIVE, HOLDOUT, POINT, axial, columns, measure, mismatch
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph

DOCS = Path(__file__).resolve().parents[1] / "docs"
REPO = "https://github.com/andreaenea0/offpath"
INK, GREEN, GREY = "#14283E", "#096F66", "#536579"
W, H = A4
L = 54
R = W - L
FONTS = Path(get_data_path()) / "fonts/ttf"


def report():
    for name, file in [
        ("Text", "STIXGeneral"),
        ("Bold", "STIXGeneralBol"),
        ("Italic", "STIXGeneralItalic"),
        ("Sans", "DejaVuSans"),
        ("Label", "DejaVuSans-Bold"),
    ]:
        pdfmetrics.registerFont(TTFont(name, FONTS / f"{file}.ttf"))
    pdfmetrics.registerFontFamily("Text", normal="Text", bold="Bold", italic="Italic")
    c = Canvas(str(DOCS / "parity.pdf"), pagesize=A4, invariant=True)
    c.setTitle("Supercell shape and the missing odd response")
    c.setAuthor("OffPath")

    def label(x, y, text, font="Sans", size=9, color=GREY, right=False):
        c.setFont(font, size)
        c.setFillColor(HexColor(color))
        (c.drawRightString if right else c.drawString)(x, H - y, text)

    def rule(y, color="#C8D4DC"):
        c.setLineWidth(0.55)
        c.setStrokeColor(HexColor(color))
        c.line(L, H - y, R, H - y)

    def block(y, text, size=11.7, step=15.1):
        p = Paragraph(
            text,
            ParagraphStyle(
                "main", fontName="Text", fontSize=size, leading=step, textColor=HexColor(INK)
            ),
        )
        _, height = p.wrap(R - L, 500)
        p.drawOn(c, L, H - y - height)
        return y + height

    def heading(y, text):
        label(L, y, text, "Label", 10.1, GREEN)

    def page(number):
        label(L, 36, "OffPath", "Label", 10.5, INK)
        label(L + 62, 36, "TECHNICAL NOTE   /   03", "Sans", 8.3)
        label(R, 36, "Lattice dynamics     /     December 2026", right=True)
        rule(46, INK)
        rule(795)
        label(L, 813, "github.com/andreaenea0/offpath", "Sans", 8.4, GREEN)
        c.linkURL(REPO, (L, H - 816, L + 156, H - 803))
        label(R, 813, f"Research software     /     {number}", "Sans", 8.4, right=True)

    def table(y, headings, data, columns):
        rule(y - 15, INK)
        for i, row in enumerate([headings] + data):
            for j, (x, text) in enumerate(zip(columns, row, strict=True)):
                label(
                    x,
                    y + 20 * i,
                    text,
                    "Label" if i == 0 else "Sans",
                    8.5 if i == 0 else 9.5,
                    INK if i else GREY,
                    right=j > 0,
                )
            if i == 0:
                rule(y + 6)
        rule(y + 20 * len(data) + 8, INK)

    page(1)
    label(L, 92, "Supercell shape and the missing odd response", "Text", 26, INK)
    block(
        103,
        "<i>A parity test for periodic forces and a prediction in CdGeO<sub>3</sub></i>",
        15,
        18,
    )
    block(
        139,
        """Can one measure a new force response without adding atoms? For 4,459 of 4,721
        eligible records in a public phonon archive, a change in supercell shape opens an odd
        channel while preserving or increasing the shortest periodic distance. A specific response
        can still vanish on that new grid. In CdGeO<sub>3</sub>, one entry agrees
        within 1.1% while the full block rules out a common scalar profile.""",
    )
    heading(229, "Which information is lost?")
    block(
        241,
        """Write the supercell as <i>SA</i> in a primitive row basis <i>A</i>. Periodic
        forces determine the matrices at <i>Sq</i> integral. A same-site image block <i>C</i>
        and its reverse contribute an imaginary part proportional to
        (<i>C</i> − <i>C</i><super>T</super>) sin(2π<i>q</i> · <i>R</i>).
        All sine factors vanish for every image <i>R</i> on the grid exactly when
        2<i>S</i><super>−1</super> is integral. Each sampled point then equals its negative
        modulo a reciprocal vector. Increasing the force precision cannot recover that term.""",
    )
    c.drawImage(
        str(DOCS / "figures/design.png"),
        L - 4,
        H - 516,
        width=R - L + 8,
        height=(R - L + 8) * 3.95 / 11,
    )
    block(
        522,
        """<b>Figure 1.</b>   <b>a</b>   Cumulative distribution of the optimum distance change
        at fixed index with at least one distinct opposite pair. The upper tail extends to +190%.
        <b>b</b>   All index-four sublattices of the NIMS geometry. Symbol area counts designs.
        Overlapping classes are offset at zero. The arrow selects a cell containing (2, 2, 1)/4.
        See page 2 for the response function.""",
        10.2,
        12.6,
    )
    heading(595, "What changes at fixed atom count?")
    block(
        608,
        """In Phonix v2026.03.28, 8,912 of 17,364 usable records pass the all-self-inverse
        test. Four more records lack required metadata. At indices one and two no other outcome
        is possible. At four and eight we enumerate every sublattice and compare shortest
        translations using exact integer arithmetic on the supplied binary64 lattice vectors.""",
    )
    table(
        696,
        ["Index", "All self-inverse", "Longer", "Equal", "Shorter"],
        [["4", "3,738", "2,480", "1,001", "257"], ["8", "983", "859", "119", "5"]],
        [L, 238, 339, 431, R],
    )
    block(
        755,
        """A geometric opportunity is not an error rate. A local inversion centre can forbid the
        response. A new cell can lose point symmetry, discard measurements or need more displacements.""",
        10.3,
        12.5,
    )
    c.showPage()

    page(2)
    label(L, 92, "From a blind direction to a prediction", "Text", 26, INK)
    block(
        114,
        """For the NIMS geometry of CdGeO<sub>3</sub>, one finite-range ambiguity preserves
        the short-range source matrices and nine ideal symmetry segments. Its same-site imaginary
        entries are proportional to a function of (<i>x, y, z</i>) = 2π<i>q</i>.""",
    )
    label(
        L + 23,
        186,
        "g(q)  =  sin x + sin y + 2 sin z − sin(x + z) − sin(y + z).",
        "Italic",
        15,
        INK,
    )
    block(
        207,
        """The largest minimum image distance among index-four cells with an opposite pair
        is 10.205 Å. That cell samples ±(1, −1, 2)/4 and misses this signal. The cell in Fig. 1b
        keeps the source distance of 9.692 Å and reaches |<i>g</i>| = 4. Both have 80 atoms.
        Retaining all four source points and adding the target in one cell requires 160 atoms.""",
    )
    heading(295, "A prospective check at 600 Ry")
    block(
        309,
        """We asked if this function accounts for the <i>zy</i> response at
        oxygen 8. Going from (1, 1, 1)/3 to (2, 2, 1)/4 predicts a ratio of 4/(3√3).
        We fixed that ratio, site, signs, displacements and electronic settings in
        <a color="#096F66" href="https://github.com/andreaenea0/offpath/blob/270bb49d7007f18118368c6283f29ea8aed26c9c/docs/prediction.md">commit 270bb49</a>
        before the new force evaluations. The 900 Ry comparison is a subsequent numerical control.""",
    )
    rows = []
    for cutoff in (600, 900):
        base, _ = measure(ARCHIVE, (1, 1, 1), 3, cutoff)
        predicted = base * 4 / (3 * np.sqrt(3))
        measured, defect = measure(HOLDOUT, POINT, 4, cutoff)
        for j, channel in enumerate(["Im Dzy", "−Im Dyz"]):
            rows.append(
                [
                    f"{cutoff}    {channel}",
                    f"{base[j]:.5f}",
                    f"{predicted[j]:.5f}",
                    f"{measured[j]:.5f}",
                    f"{100 * (measured[j] / predicted[j] - 1):+.2f}%",
                    f"{100 * defect[j]:.2f}%",
                ]
            )
    table(
        402,
        ["Ry      Entry", "60 atoms", "Prediction", "80 atoms", "Difference", "Sum defect"],
        rows,
        [L, 202, 284, 362, 445, R],
    )
    block(
        504,
        """<b>Table 2.</b>   Entries in THz². Each row uses separate positive and negative shifts.
        The difference is relative to the prediction. The last column divides the norm of the
        summed force derivative by the Frobenius norm of the unweighted derivative column.""",
        10.2,
        12.6,
    )
    heading(567, "Interpretation and limits")
    block(
        581,
        """The 600 Ry results are within 1.1% of prediction. At 900 Ry both differ by about 1.3%.
        The sum defect decreases on the finer grid. A uniform drift cancels in both
        Fourier projections. Spatially varying numerical errors can remain. These calculations
        used CP2K 2025.1, PBE, GTH potentials, DZVP-MOLOPT-SR, electronic Γ sampling and
        ±0.010 Å shifts. Changing the cell also changes electronic sampling. Two points cannot
        establish a unique interaction range, validate the full matrix or decide stability.""",
    )
    rule(688)
    block(
        702,
        f"""<b>Sources and replay</b>   M. Ohnishi et al., <i>npj Comput. Mater.</i> <b>12</b>, 150 (2026),
        <a color="#096F66" href="https://doi.org/10.1038/s41524-026-02033-w">Phonix</a>.
        A. Togo, <a color="#096F66" href="https://mdr.nims.go.jp/concern/datasets/8336h5937">NIMS mp-2951</a>.
        Source data under CC BY 4.0. Electronic calculations by OffPath with
        <a color="#096F66" href="https://doi.org/10.1063/5.0007045">CP2K</a>.
        See <a color="#096F66" href="{REPO}/blob/main/docs/phonix.md">the parity argument and enumeration</a>,
        <a color="#096F66" href="{REPO}/blob/main/docs/locality.pdf">the path construction</a> and
        <a color="#096F66" href="{REPO}/blob/main/docs/prediction.md">the force transcripts and reproduction commands</a>.""",
        10.4,
        13.7,
    )
    c.showPage()
    page(3)
    label(L, 92, "Where the scalar explanation fails", "Text", 26, INK)
    block(
        115,
        """The other two entries in the same force records give a much stricter test.
        These comparisons are exploratory. We also displaced the oxygen along <i>x</i> at
        900 Ry to measure the reverse entries independently. This gives the full local
        3 × 3 block at both points and a check that does not depend on the choice of axes.""",
    )
    c.drawImage(
        str(DOCS / "figures/response.png"),
        L - 4,
        H - 373,
        width=R - L + 8,
        height=(R - L + 8) * 3.95 / 11,
    )
    block(
        381,
        """<b>Figure 2.</b>   <b>a</b>   Use the skew part <i>A</i> of the imaginary site block.
        Extrapolating the three entries gives a close match only for <i>zy</i>.
        <b>b</b>   Orthogonal coordinates in the plane spanned by the measured axial vectors.
        A scalar function times a fixed skew matrix would make the vectors collinear.""",
        10.2,
        12.6,
    )
    heading(444, "How much must the measurements change?")
    block(
        459,
        """Write <i>u</i> and <i>v</i> for the vectors (<i>A</i><sub>zy</sub>, <i>A</i><sub>xz</sub>,
        <i>A</i><sub>yx</sub>) at the three-cell and four-cell points. Stack them as the rows of
        <i>M</i>. For the fixed ratio <i>r</i> = 4/(3√3), the nearest allowed pair has the form
        (<i>b</i>, <i>rb</i>). Orthogonal projection gives the minimum relative residual""",
    )
    a, _ = columns(ARCHIVE, (1, 1, 1), 3, 900)
    b, _ = columns(HOLDOUT, POINT, 4, 900)
    u, v = axial(a), axial(b)
    fixed, free = mismatch(u, v)
    block(
        524,
        f"""<i>E</i> = ‖<i>v</i> − <i>r u</i>‖ / (√(1 + <i>r</i>²) ‖<i>M</i>‖<sub>F</sub>) = <b>{100 * fixed:.2f}%</b>.""",
        15,
        20,
    )
    block(
        570,
        f"""Now allow any scalar profile, including a different ratio chosen after seeing both
        measurements. The best common direction is the leading right singular vector of
        <i>M</i>. The remaining relative error is the smaller singular value divided by the
        Frobenius norm, <b>{100 * free:.2f}%</b>. Even the best common direction misses a substantial
        part of this two-point signal. Both residuals are invariant under Cartesian rotation.""",
    )
    heading(678, "What this rules out")
    block(
        693,
        """At 8.193 Å the only same-site changes preserving the archived source grid and ideal
        path have the fixed profile above. The archived site block itself has zero imaginary part.
        Such a correction cannot reproduce both computed blocks. This is a conditional mismatch
        between models. It cannot locate the missing interaction or separate the effects of the
        cutoff, path constraints, interpolation and electronic sampling.""",
    )
    c.showPage()
    c.save()


if __name__ == "__main__":
    report()
