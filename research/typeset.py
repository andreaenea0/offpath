"""Shared layout of the experimental notes."""

from pathlib import Path

from matplotlib import get_data_path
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


def document(filename, title, number):
    for name, file in [
        ("Text", "STIXGeneral"),
        ("Bold", "STIXGeneralBol"),
        ("Italic", "STIXGeneralItalic"),
        ("Sans", "DejaVuSans"),
        ("Label", "DejaVuSans-Bold"),
    ]:
        pdfmetrics.registerFont(TTFont(name, FONTS / f"{file}.ttf"))
    pdfmetrics.registerFontFamily("Text", normal="Text", bold="Bold", italic="Italic")
    c = Canvas(str(DOCS / filename), pagesize=A4, invariant=True)
    c.setTitle(title)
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

    def page(page_number):
        label(L, 36, "OffPath", "Label", 10.5, INK)
        label(L + 62, 36, f"TECHNICAL NOTE   /   {number:02d}", "Sans", 8.3)
        label(R, 36, "Lattice dynamics     /     December 2026", right=True)
        rule(46, INK)
        rule(795)
        label(L, 813, "github.com/andreaenea0/offpath", "Sans", 8.4, GREEN)
        c.linkURL(REPO, (L, H - 816, L + 156, H - 803))
        label(R, 813, f"Research software     /     {page_number}", "Sans", 8.4, right=True)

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

    return c, label, rule, block, heading, page, table
