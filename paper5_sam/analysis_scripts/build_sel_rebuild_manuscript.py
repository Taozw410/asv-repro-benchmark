#!/usr/bin/env python3
"""Build the reconstructed Soil Ecology Letters manuscript DOCX."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
SOURCE = REBUILD / "00_Source" / "Manuscript_SEL.md"
CAPTIONS = REBUILD / "00_Source" / "Figure_Captions_SEL.md"
OUTPUT = REBUILD / "01_Manuscript" / "Manuscript_SEL_reconstructed.docx"
FIGURE_DIR = REBUILD / "02_Figures"


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_borders(cell, color: str = "D9D9D9", size: str = "4") -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    borders = tc_pr.first_child_found_in("w:tcBorders")
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tc_pr.append(borders)
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        element = borders.find(qn(f"w:{edge}"))
        if element is None:
            element = OxmlElement(f"w:{edge}")
            borders.append(element)
        element.set(qn("w:val"), "single")
        element.set(qn("w:sz"), size)
        element.set(qn("w:space"), "0")
        element.set(qn("w:color"), color)


def add_page_number(paragraph) -> None:
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = " PAGE "
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = "1"
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instruction, separate, text, end])


def set_line_numbering(section) -> None:
    sect_pr = section._sectPr
    ln_num_type = sect_pr.find(qn("w:lnNumType"))
    if ln_num_type is None:
        ln_num_type = OxmlElement("w:lnNumType")
        insert_before = None
        for tag in ("w:pgNumType", "w:cols", "w:formProt", "w:vAlign",
                    "w:noEndnote", "w:titlePg", "w:textDirection",
                    "w:bidi", "w:rtlGutter", "w:docGrid"):
            insert_before = sect_pr.find(qn(tag))
            if insert_before is not None:
                break
        if insert_before is not None:
            insert_before.addprevious(ln_num_type)
        else:
            sect_pr.append(ln_num_type)
    ln_num_type.set(qn("w:countBy"), "1")
    ln_num_type.set(qn("w:start"), "1")
    ln_num_type.set(qn("w:restart"), "continuous")


def configure_styles(document: Document) -> None:
    styles = document.styles
    normal = styles["Normal"]
    normal.font.name = "Times New Roman"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    normal.font.size = Pt(11.5)
    normal.paragraph_format.line_spacing = 1.5
    normal.paragraph_format.space_after = Pt(5)

    for style_name, size in (("Title", 18), ("Heading 1", 14), ("Heading 2", 12)):
        style = styles[style_name]
        style.font.name = "Arial"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "SimHei")
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        ppr = style._element.get_or_add_pPr()
        for border in ppr.findall(qn("w:pBdr")):
            ppr.remove(border)

    styles["Title"].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    styles["Title"].paragraph_format.space_after = Pt(14)
    styles["Heading 1"].paragraph_format.space_before = Pt(12)
    styles["Heading 1"].paragraph_format.space_after = Pt(5)
    styles["Heading 2"].paragraph_format.space_before = Pt(9)
    styles["Heading 2"].paragraph_format.space_after = Pt(4)


def add_runs(paragraph, text: str, size: float | None = None) -> None:
    pattern = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*)")
    for token in pattern.split(text):
        if not token:
            continue
        bold = token.startswith("**") and token.endswith("**")
        italic = token.startswith("*") and token.endswith("*") and not bold
        value = token[2:-2] if bold else token[1:-1] if italic else token
        run = paragraph.add_run(value)
        run.bold = bold
        run.italic = italic
        if size is not None:
            run.font.size = Pt(size)


def parse_captions(path: Path) -> dict[int, str]:
    text = path.read_text(encoding="utf-8")
    matches = re.finditer(
        r"\*\*Figure\s+(\d+)\.\*\*\s*(.*?)(?=\n\n\*\*Figure\s+\d+\.\*\*|\n\nAbbreviation note:|\Z)",
        text,
        flags=re.S,
    )
    captions: dict[int, str] = {}
    for match in matches:
        body = re.sub(r"\s+", " ", match.group(2)).strip()
        captions[int(match.group(1))] = body
    return captions


def add_figure(document: Document, number: int, caption: str) -> None:
    path = FIGURE_DIR / f"Figure_{number}.png"
    if not path.is_file():
        raise FileNotFoundError(path)
    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.space_before = Pt(6)
    paragraph.paragraph_format.space_after = Pt(3)
    paragraph.add_run().add_picture(str(path), width=Inches(6.2))

    caption_paragraph = document.add_paragraph()
    caption_paragraph.paragraph_format.space_after = Pt(9)
    caption_paragraph.paragraph_format.line_spacing = 1.1
    run = caption_paragraph.add_run(f"Figure {number}. ")
    run.bold = True
    run.font.size = Pt(9)
    run = caption_paragraph.add_run(caption)
    run.font.size = Pt(9)


def add_table(document: Document, rows: list[list[str]]) -> None:
    table = document.add_table(rows=len(rows), cols=len(rows[0]))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    table.style = "Table Grid"
    for row_index, values in enumerate(rows):
        tr_pr = table.rows[row_index]._tr.get_or_add_trPr()
        tr_pr.append(OxmlElement("w:cantSplit"))
        if row_index == 0:
            tr_pr.append(OxmlElement("w:tblHeader"))
        for col_index, value in enumerate(values):
            cell = table.cell(row_index, col_index)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            set_cell_borders(cell)
            if row_index == 0:
                set_cell_shading(cell, "1F4E79")
            elif row_index % 2 == 0:
                set_cell_shading(cell, "EAF2F8")
            paragraph = cell.paragraphs[0]
            paragraph.paragraph_format.space_after = Pt(1)
            paragraph.paragraph_format.line_spacing = 1.0
            paragraph.alignment = (
                WD_ALIGN_PARAGRAPH.LEFT if col_index in (0, len(values) - 1)
                else WD_ALIGN_PARAGRAPH.CENTER
            )
            run = paragraph.add_run(value)
            run.font.name = "Arial"
            run.font.size = Pt(8.2)
            if row_index == 0:
                run.font.color.rgb = RGBColor(255, 255, 255)
                run.bold = True
    document.add_paragraph().paragraph_format.space_after = Pt(3)


def build() -> None:
    captions = parse_captions(CAPTIONS)
    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    document = Document()
    configure_styles(document)
    section = document.sections[0]
    section.top_margin = Cm(2.4)
    section.bottom_margin = Cm(2.4)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)
    set_line_numbering(section)
    footer = section.footer
    footer.is_linked_to_previous = False
    add_page_number(footer.paragraphs[0])

    index = 0
    in_references = False
    while index < len(lines):
        line = lines[index].rstrip()
        stripped = line.strip()
        if not stripped:
            index += 1
            continue
        if stripped.startswith("# "):
            paragraph = document.add_paragraph(style="Title")
            add_runs(paragraph, stripped[2:])
            index += 1
            continue
        if stripped.startswith("## "):
            heading = stripped[3:]
            document.add_paragraph(heading, style="Heading 1")
            if heading == "References":
                in_references = True
            index += 1
            continue
        if stripped.startswith("### "):
            document.add_paragraph(stripped[4:], style="Heading 2")
            index += 1
            continue
        figure_match = re.fullmatch(r"\[Figure\s+(\d+)\s+near here\]", stripped)
        if figure_match:
            number = int(figure_match.group(1))
            add_figure(document, number, captions[number])
            index += 1
            continue
        if stripped.startswith("|") and stripped.endswith("|"):
            raw_rows: list[list[str]] = []
            while index < len(lines):
                candidate = lines[index].strip()
                if not (candidate.startswith("|") and candidate.endswith("|")):
                    break
                values = [value.strip() for value in candidate.strip("|").split("|")]
                if not all(re.fullmatch(r":?-{3,}:?", value) for value in values):
                    raw_rows.append(values)
                index += 1
            if raw_rows:
                add_table(document, raw_rows)
            continue

        paragraph_text = [stripped]
        index += 1
        while index < len(lines):
            candidate = lines[index].strip()
            if not candidate or candidate.startswith(("#", "|", "[Figure")):
                break
            paragraph_text.append(candidate)
            index += 1
        paragraph = document.add_paragraph()
        joined = " ".join(paragraph_text)
        if joined.startswith("**Table "):
            paragraph.paragraph_format.keep_with_next = True
            paragraph.paragraph_format.keep_together = True
        left_aligned = (
            in_references
            or joined.startswith("The 45 discovery-set BioProject accessions")
            or "https://doi.org/" in joined
        )
        paragraph.alignment = (
            WD_ALIGN_PARAGRAPH.LEFT
            if left_aligned
            else WD_ALIGN_PARAGRAPH.JUSTIFY
        )
        add_runs(paragraph, joined)

    props = document.core_properties
    props.title = "Low-abundance bacterial 16S rRNA sequences recur across cereal rhizosphere studies but do not define a quantitative core"
    props.author = ""
    props.last_modified_by = ""
    props.subject = ""
    props.comments = ""
    props.category = ""
    props.keywords = ""
    props.revision = 1
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    document.save(OUTPUT)
    print(OUTPUT)


if __name__ == "__main__":
    build()
