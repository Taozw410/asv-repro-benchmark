#!/usr/bin/env python3
"""Build the SEL title page and cover letter from canonical Markdown sources."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
SOURCE = REBUILD / "00_Source"
TITLE_SOURCE = SOURCE / "Title_Page_SEL.md"
COVER_SOURCE = SOURCE / "Cover_Letter_SEL.md"
TITLE_OUTPUT = REBUILD / "Title_Page" / "Title_Page_SEL.docx"
COVER_OUTPUT = REBUILD / "Cover_Letter" / "Cover_Letter_SEL.docx"


def configure_document(
    document: Document,
    *,
    body_size: float = 10.5,
    line_spacing: float = 1.0,
) -> None:
    normal = document.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    normal.font.size = Pt(body_size)
    normal.paragraph_format.line_spacing = line_spacing
    normal.paragraph_format.space_after = Pt(3)

    for style_name, size in (("Title", 17), ("Heading 1", 11), ("Heading 2", 10.5)):
        style = document.styles[style_name]
        style.font.name = "Times New Roman"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        ppr = style._element.get_or_add_pPr()
        for border in ppr.findall(qn("w:pBdr")):
            ppr.remove(border)

    for section in document.sections:
        section.top_margin = Cm(1.9)
        section.bottom_margin = Cm(1.9)
        section.left_margin = Cm(2.2)
        section.right_margin = Cm(2.2)


def add_inline(paragraph, text: str, size: float | None = None) -> None:
    for token in re.split(r"(\*\*.+?\*\*)", text):
        if not token:
            continue
        bold = token.startswith("**") and token.endswith("**")
        value = token[2:-2] if bold else token
        run = paragraph.add_run(value)
        run.bold = bold
        if size is not None:
            run.font.size = Pt(size)


def markdown_blocks(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8")
    return [block.strip() for block in re.split(r"\n\s*\n", text) if block.strip()]


def render_title_page() -> None:
    blocks = markdown_blocks(TITLE_SOURCE)
    document = Document()
    configure_document(document, body_size=9.8, line_spacing=0.98)

    journal = document.add_paragraph()
    journal.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = journal.add_run("Soil Ecology Letters")
    run.bold = True
    run.font.size = Pt(12)

    title_heading = document.add_paragraph(style="Title")
    title_heading.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title_heading.paragraph_format.space_after = Pt(8)
    title_heading.add_run("Title Page")

    for block in blocks[2:]:
        if block.startswith("**Title:**"):
            paragraph = document.add_paragraph()
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            paragraph.paragraph_format.space_after = Pt(7)
            add_inline(paragraph, block.replace("**Title:** ", ""), size=16)
            for run in paragraph.runs:
                run.bold = True
            continue
        if block.startswith("**Authors:**"):
            paragraph = document.add_paragraph()
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            paragraph.paragraph_format.space_after = Pt(4)
            add_inline(paragraph, block, size=12)
            continue
        if block.startswith("**Article type:**") or block.startswith("**Running title:**"):
            paragraph = document.add_paragraph()
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            add_inline(paragraph, block)
            continue
        paragraph = document.add_paragraph()
        if block.startswith("a ") or block.startswith("b ") or block.startswith("* Corresponding") or block.startswith("Ziwei Tao:") or block.startswith("Jian Xie:") or block.startswith("Fan Yang:"):
            paragraph.paragraph_format.left_indent = Cm(0.5)
        add_inline(paragraph, block)

    props = document.core_properties
    props.title = "Title Page - Soil Ecology Letters"
    props.author = "Ziwei Tao; Jian Xie; Fan Yang"
    props.last_modified_by = ""
    props.subject = "Soil Ecology Letters submission"
    props.comments = ""
    TITLE_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    document.save(TITLE_OUTPUT)


def render_cover_letter() -> None:
    blocks = markdown_blocks(COVER_SOURCE)
    document = Document()
    configure_document(document, body_size=10.3, line_spacing=1.0)

    title = document.add_paragraph(style="Title")
    title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    title.paragraph_format.space_after = Pt(8)
    title.add_run("Cover Letter")

    body_started = False
    for block in blocks[1:]:
        paragraph = document.add_paragraph()
        stripped = block.replace("\n", " ")
        if stripped in {"Dear Editor,", "Sincerely,", "Thank you for your consideration."}:
            paragraph.paragraph_format.space_before = Pt(4)
        if stripped.startswith("30 November 2026"):
            paragraph.paragraph_format.space_after = Pt(7)
        if stripped.startswith("Editor-in-Chief"):
            paragraph.paragraph_format.space_after = Pt(7)
        if stripped.startswith("Ziwei Tao, on behalf"):
            body_started = True
            paragraph.paragraph_format.space_before = Pt(5)
        add_inline(paragraph, stripped)

    props = document.core_properties
    props.title = "Cover Letter - Soil Ecology Letters"
    props.author = "Ziwei Tao"
    props.last_modified_by = ""
    props.subject = "Soil Ecology Letters submission"
    props.comments = ""
    COVER_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    document.save(COVER_OUTPUT)


def main() -> None:
    render_title_page()
    render_cover_letter()
    print(TITLE_OUTPUT)
    print(COVER_OUTPUT)


if __name__ == "__main__":
    main()
