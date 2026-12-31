"""Vector plate for the technical note. Requires reportlab and the Phonopy extra."""

import math
from pathlib import Path

import numpy as np
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from tomography import CUBE, DATA, MIXED

from offpath import from_phonopy, load_phonopy
from offpath.sampling import SamplingPlan

INK = "#142840"
BLUE = "#23588A"
RED = "#B23C22"
SLATE = "#475F73"
PALE = "#CFD9DE"
TEAL = "#087364"
PAPER = "#FFFFFF"
OUT = Path(__file__).resolve().parents[1] / "docs/figures"


def spectra():
    ph = load_phonopy(DATA / "examples/2951.yaml.xz")
    crystal = from_phonopy(ph).crystal
    for probes in [CUBE, MIXED]:
        plan = SamplingPlan(crystal, "8.193", probes)
        r = plan.support[4, 7]
        z = np.exp(2j * np.pi * plan.points @ np.asarray(r).T)
        yield np.linalg.svd(
            np.vstack([z.real, z.imag]) / math.sqrt(len(probes)), compute_uv=False
        )


def draw():
    c = Canvas(str(OUT / "sampling.pdf"), pagesize=(760, 259), invariant=True)
    c.setTitle("CdGeO3 | A blind direction on the uniform mesh")
    c.setAuthor("OffPath")

    def label(x, y, s, size=11, color=SLATE, font="Helvetica", align="left"):
        c.setFillColor(HexColor(color))
        c.setFont(font, size)
        {"left": c.drawString, "mid": c.drawCentredString, "right": c.drawRightString}[align](
            x, y, s
        )

    def line(x, y, r, t, color=PALE, width=0.6, dash=()):
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        c.setDash(list(dash))
        c.line(x, y, r, t)
        c.setDash()

    def mark(x, y, color, solid=True, r=3.5):
        c.setStrokeColor(HexColor(PAPER if solid else color))
        c.setFillColor(HexColor(color if solid else PAPER))
        c.setLineWidth(1.25)
        c.circle(x, y, r, stroke=1, fill=1)

    def curve(points, color, width):
        c.setLineWidth(width)
        c.setStrokeColor(HexColor(color))
        p = c.beginPath()
        p.moveTo(*points[0])
        for xy in points[1:]:
            p.lineTo(*xy)
        c.drawPath(p)

    for x, k, t in [
        (26, "a", "Two images, one measured phase"),
        (412, "b", "Recovering ten coefficients"),
    ]:
        label(x, 232, k, 13, RED, "Helvetica-Bold")
        label(x + 20, 232, t, 18.5, INK, "Times-Roman")
    label(26, 207, "Magnitude of the phase difference", 11, SLATE)
    label(412, 207, "Singular value per square root of sample count", 11, SLATE)

    def x(u):
        return 43 + 306 * u

    def y(v):
        return 53 + 64 * v

    for v in [0, 1, 2]:
        line(x(0), y(v), x(1), y(v))
        label(31, y(v) - 4, str(v), align="right")
    for u, s in [(0, "0"), (0.25, "1/4"), (1 / 3, "1/3"), (2 / 3, "2/3"), (1, "1")]:
        label(x(u), 34, s, color=TEAL if u == 0.25 else SLATE, align="mid")
    curve([(x(k / 600), y(2 * abs(math.sin(math.pi * k / 200)))) for k in range(601)], INK, 1.7)
    for u in [0, 1 / 3, 2 / 3, 1]:
        mark(x(u), y(0), RED, False)
    line(x(0.25), y(0), x(0.25), y(math.sqrt(2)), TEAL, 1, (3, 2))
    mark(x(0.25), y(math.sqrt(2)), TEAL, True, 4.7)
    label(x(0.25) + 9, y(math.sqrt(2)) + 1, "1.414", 11.3, TEAL, "Helvetica-Bold")
    label(196, 10, "Third reciprocal coordinate", 11, INK, align="mid")
    a, b = list(spectra())

    def t(k):
        return 434 + 33 * k

    def v(z):
        return 53 + 86 * z

    for z in [0, 0.5, 1, 1.5]:
        line(t(0) - 7, v(z), t(9) + 7, v(z))
        label(417, v(z) - 4, f"{z:g}", align="right")
    for k in range(len(a)):
        label(t(k), 34, str(k + 1), align="mid")
    for s, col, dx in [(a, RED, -1.7), (b, TEAL, 1.7)]:
        curve([(t(k) + dx, v(z)) for k, z in enumerate(s)], col, 1.25)
        for k, z in enumerate(s):
            mark(t(k) + dx, v(z), col, col == TEAL)
    label(t(6), v(1) + 10, "27 uniform", 11, RED, "Helvetica-Bold")
    label(t(5), v(0.50), "6 mixed", 11, TEAL, "Helvetica-Bold")
    label(t(9) - 11, v(0) + 4, "zero", 10.5, RED, align="right")
    label(582, 10, "Singular value index", 11, INK, align="mid")
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw()
