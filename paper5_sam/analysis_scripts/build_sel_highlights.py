#!/usr/bin/env python3
"""Build the editable SEL Highlights DOCX from the canonical Markdown file."""

from __future__ import annotations

from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
SOURCE = REBUILD / "00_Source" / "Highlights_SEL.md"
OUTPUT = REBUILD / "03_Highlights" / "Highlights_SEL.docx"


def main() -> None:
    bullets = [
        line[2:].strip()
        for line in SOURCE.read_text(encoding="utf-8").splitlines()
        if line.startswith("- ")
    ]
    if not 3 <= len(bullets) <= 5:
        raise ValueError(f"Expected 3-5 highlights, found {len(bullets)}")
    if any(len(item) > 85 for item in bullets):
        raise ValueError("A highlight exceeds the 85-character limit")

    document = Document()
    normal = document.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    normal.font.size = Pt(11)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.space_after = Pt(8)

    for section in document.sections:
        section.top_margin = Cm(2.4)
        section.bottom_margin = Cm(2.4)
        section.left_margin = Cm(2.4)
        section.right_margin = Cm(2.4)

    title_style = document.styles["Title"]
    title_style.font.name = "Times New Roman"
    title_style._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    title_style.font.size = Pt(18)
    title_style.font.bold = True
    title_style.font.color.rgb = RGBColor(0, 0, 0)
    ppr = title_style._element.get_or_add_pPr()
    for border in ppr.findall(qn("w:pBdr")):
        ppr.remove(border)

    title = document.add_paragraph("Highlights", style="Title")
    title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    title.paragraph_format.space_after = Pt(16)

    for item in bullets:
        paragraph = document.add_paragraph(style="List Bullet")
        paragraph.paragraph_format.left_indent = Cm(0.75)
        paragraph.paragraph_format.first_line_indent = Cm(-0.5)
        paragraph.paragraph_format.space_after = Pt(9)
        paragraph.add_run(item)

    props = document.core_properties
    props.title = "Highlights - Soil Ecology Letters"
    props.author = "Ziwei Tao; Jian Xie; Fan Yang"
    props.last_modified_by = ""
    props.subject = "Soil Ecology Letters submission"
    props.comments = ""
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    document.save(OUTPUT)
    print(OUTPUT)


if __name__ == "__main__":
    main()
