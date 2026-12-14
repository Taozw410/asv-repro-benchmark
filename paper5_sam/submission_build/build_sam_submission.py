#!/usr/bin/env python3
"""Build the Systematic and Applied Microbiology submission DOCX files."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor

PACKAGE = Path(__file__).resolve().parents[1]
SRC = PACKAGE / "manuscript_source"
DATA = PACKAGE / "derived_data"
FIGURES = PACKAGE / "figures"
OUT = PACKAGE / "built_submission"

TITLE = (
    "Common-window standardization and biological-support thresholds alter "
    "apparent cross-study recurrence of low-abundance 16S rRNA sequences"
)


def set_font(style, name: str, size: float, bold: bool | None = None) -> None:
    style.font.name = name
    style._element.rPr.rFonts.set(qn("w:eastAsia"), name)
    style.font.size = Pt(size)
    if bold is not None:
        style.font.bold = bold
    style.font.color.rgb = RGBColor(0, 0, 0)


def configure_styles(document: Document, *, manuscript: bool = True) -> None:
    styles = document.styles
    set_font(styles["Normal"], "Times New Roman", 11.0 if manuscript else 10.5)
    styles["Normal"].paragraph_format.space_after = Pt(5 if manuscript else 3)
    styles["Normal"].paragraph_format.line_spacing = 1.5 if manuscript else 1.08
    for style_name, size in (
        ("Title", 17 if manuscript else 16),
        ("Heading 1", 13 if manuscript else 12),
        ("Heading 2", 11.5 if manuscript else 11),
    ):
        set_font(styles[style_name], "Times New Roman", size, True)
        ppr = styles[style_name]._element.get_or_add_pPr()
        for border in ppr.findall(qn("w:pBdr")):
            ppr.remove(border)
    styles["Title"].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    styles["Title"].paragraph_format.space_after = Pt(12)
    styles["Heading 1"].paragraph_format.space_before = Pt(11)
    styles["Heading 1"].paragraph_format.space_after = Pt(4)
    styles["Heading 2"].paragraph_format.space_before = Pt(8)
    styles["Heading 2"].paragraph_format.space_after = Pt(3)


def configure_page(document: Document, *, manuscript: bool = False) -> None:
    section = document.sections[0]
    section.top_margin = Cm(2.2 if manuscript else 1.9)
    section.bottom_margin = Cm(2.2 if manuscript else 1.9)
    section.left_margin = Cm(2.4 if manuscript else 2.1)
    section.right_margin = Cm(2.4 if manuscript else 2.1)
    if manuscript:
        add_line_numbering(section)
        add_page_number(section.footer.paragraphs[0])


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


def add_line_numbering(section) -> None:
    sect_pr = section._sectPr
    existing = sect_pr.find(qn("w:lnNumType"))
    if existing is None:
        existing = OxmlElement("w:lnNumType")
        insert_before = None
        for tag in (
            "w:pgNumType",
            "w:cols",
            "w:formProt",
            "w:vAlign",
            "w:noEndnote",
            "w:titlePg",
            "w:textDirection",
            "w:bidi",
            "w:rtlGutter",
            "w:docGrid",
        ):
            insert_before = sect_pr.find(qn(tag))
            if insert_before is not None:
                break
        if insert_before is not None:
            insert_before.addprevious(existing)
        else:
            sect_pr.append(existing)
    existing.set(qn("w:countBy"), "1")
    existing.set(qn("w:start"), "1")
    existing.set(qn("w:restart"), "continuous")


INLINE = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*|\^[A-Za-z0-9,*]+)")


def add_runs(paragraph, text: str, size: float | None = None) -> None:
    for token in INLINE.split(text):
        if not token:
            continue
        bold = token.startswith("**") and token.endswith("**")
        italic = token.startswith("*") and token.endswith("*") and not bold
        superscript = token.startswith("^") and len(token) > 1
        if bold:
            value = token[2:-2]
        elif italic:
            value = token[1:-1]
        elif superscript:
            value = token[1:]
        else:
            value = token
        run = paragraph.add_run(value)
        run.bold = bold
        run.italic = italic
        if superscript:
            run.font.superscript = True
        if size is not None:
            run.font.size = Pt(size)


def parse_captions(path: Path) -> dict[int, str]:
    text = path.read_text(encoding="utf-8")
    matches = re.finditer(
        r"\*\*Figure\s+(\d+)\.\*\*\s*(.*?)(?=\n\n\*\*Figure\s+\d+\.\*\*|\n\nAbbreviation note:|\Z)",
        text,
        flags=re.S,
    )
    result: dict[int, str] = {}
    for match in matches:
        result[int(match.group(1))] = re.sub(r"\s+", " ", match.group(2)).strip()
    return result


def set_cell_border(cell, edge: str, val: str = "nil", sz: str = "0") -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    borders = tc_pr.first_child_found_in("w:tcBorders")
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tc_pr.append(borders)
    element = borders.find(qn(f"w:{edge}"))
    if element is None:
        element = OxmlElement(f"w:{edge}")
        borders.append(element)
    element.set(qn("w:val"), val)
    element.set(qn("w:sz"), sz)
    element.set(qn("w:space"), "0")
    element.set(qn("w:color"), "000000")


def add_table(document: Document, rows: list[list[str]], *, font_size: float = 8.2) -> None:
    table = document.add_table(rows=len(rows), cols=len(rows[0]))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    for row_index, values in enumerate(rows):
        tr_pr = table.rows[row_index]._tr.get_or_add_trPr()
        tr_pr.append(OxmlElement("w:cantSplit"))
        if row_index == 0:
            tr_pr.append(OxmlElement("w:tblHeader"))
        for col_index, value in enumerate(values):
            cell = table.cell(row_index, col_index)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
                set_cell_border(cell, edge, "nil", "0")
            if row_index == 0:
                set_cell_border(cell, "top", "single", "8")
                set_cell_border(cell, "bottom", "single", "6")
            if row_index == len(rows) - 1:
                set_cell_border(cell, "bottom", "single", "8")
            paragraph = cell.paragraphs[0]
            paragraph.paragraph_format.space_after = Pt(1)
            paragraph.paragraph_format.line_spacing = 1.0
            paragraph.alignment = (
                WD_ALIGN_PARAGRAPH.LEFT
                if col_index in (0, 2, len(values) - 1)
                else WD_ALIGN_PARAGRAPH.CENTER
            )
            run = paragraph.add_run(value)
            run.font.name = "Times New Roman"
            run.font.size = Pt(font_size)
            run.bold = row_index == 0
    document.add_paragraph().paragraph_format.space_after = Pt(3)


def add_figure(document: Document, number: int, caption: str) -> None:
    path = FIGURES / f"Figure_{number}.png"
    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.space_before = Pt(5)
    paragraph.paragraph_format.space_after = Pt(2)
    paragraph.add_run().add_picture(str(path), width=Inches(6.1))
    cap = document.add_paragraph()
    cap.paragraph_format.line_spacing = 1.05
    cap.paragraph_format.space_after = Pt(8)
    run = cap.add_run(f"Figure {number}. ")
    run.bold = True
    run.font.size = Pt(8.7)
    run = cap.add_run(caption)
    run.font.size = Pt(8.7)


def markdown_to_docx(
    source: Path,
    output: Path,
    *,
    manuscript: bool = False,
    captions: dict[int, str] | None = None,
    line_numbers: bool = False,
) -> None:
    lines = source.read_text(encoding="utf-8").splitlines()
    doc = Document()
    configure_styles(doc, manuscript=manuscript)
    configure_page(doc, manuscript=manuscript)
    if line_numbers and not manuscript:
        add_line_numbering(doc.sections[0])
    in_references = False
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if not stripped:
            i += 1
            continue
        if stripped.startswith("# "):
            p = doc.add_paragraph(style="Title")
            add_runs(p, stripped[2:])
            i += 1
            continue
        if stripped.startswith("## "):
            heading = stripped[3:]
            heading_paragraph = doc.add_paragraph(heading, style="Heading 1")
            if heading == "Tables":
                heading_paragraph.paragraph_format.page_break_before = True
            if heading == "References":
                in_references = True
            if heading == "Tables":
                in_references = False
            i += 1
            continue
        if stripped.startswith("### "):
            doc.add_paragraph(stripped[4:], style="Heading 2")
            i += 1
            continue
        fig = re.fullmatch(r"\[Figure\s+(\d+)\s+near here\]", stripped)
        if fig and captions is not None:
            add_figure(doc, int(fig.group(1)), captions[int(fig.group(1))])
            i += 1
            continue
        if re.fullmatch(r"\[Table\s+\d+\s+at end\]", stripped):
            i += 1
            continue
        if stripped.startswith("|") and stripped.endswith("|"):
            rows: list[list[str]] = []
            while i < len(lines):
                candidate = lines[i].strip()
                if not (candidate.startswith("|") and candidate.endswith("|")):
                    break
                vals = [v.strip() for v in candidate.strip("|").split("|")]
                if not all(re.fullmatch(r":?-{3,}:?", v) for v in vals):
                    rows.append(vals)
                i += 1
            if rows:
                add_table(doc, rows)
            continue
        if stripped.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            add_runs(p, stripped[2:])
            i += 1
            continue
        paragraph_lines = [stripped]
        i += 1
        while i < len(lines):
            candidate = lines[i].strip()
            if not candidate or candidate.startswith(("#", "|", "[Figure", "[Table", "- ")):
                break
            paragraph_lines.append(candidate)
            i += 1
        text = " ".join(paragraph_lines)
        p = doc.add_paragraph()
        if text.startswith("**Table "):
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
        p.alignment = (
            WD_ALIGN_PARAGRAPH.LEFT
            if in_references or "https://doi.org/" in text
            else WD_ALIGN_PARAGRAPH.JUSTIFY
        )
        add_runs(p, text)
    props = doc.core_properties
    props.title = TITLE if manuscript else output.stem.replace("_", " ")
    props.author = ""
    props.last_modified_by = ""
    props.subject = ""
    props.comments = ""
    props.category = ""
    props.keywords = ""
    props.revision = 1
    output.parent.mkdir(parents=True, exist_ok=True)
    doc.save(output)


def read_csv(name: str) -> list[dict[str, str]]:
    with (DATA / name).open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def pct(value: str, digits: int = 2) -> str:
    if not value or value.upper() == "NA":
        return "NA"
    return f"{float(value) * 100:.{digits}f}%"


def build_supplementary() -> None:
    doc = Document()
    configure_styles(doc, manuscript=False)
    configure_page(doc, manuscript=False)
    p = doc.add_paragraph(style="Title")
    p.add_run("Supplementary Information")
    for text in (
        "Supplementary Information: This Supplementary Information has not been peer reviewed.",
        f"Title: {TITLE}",
        "Read me",
    ):
        p = doc.add_paragraph()
        if text == "Read me":
            p.style = "Heading 1"
            p.add_run(text)
        else:
            add_runs(p, text)
    for text in (
        "This file contains candidate-by-project evidence, low-read sensitivity, exact-positive BioSample counts and a selected project quality-control summary. Full numeric columns for the source tables are supplied in the accompanying derived-data archive.",
        "The six-character labels 75f589, d1918b, ab7b61 and 36cbb3 are display abbreviations of the candidate sequence IDs 75f589d1c98e96ac, d1918b1795fed4dc, ab7b614ee54e5a82 and 36cbb340d202d9c6.",
    ):
        doc.add_paragraph(text)

    doc.add_paragraph("Supplementary tables", style="Heading 1")
    p = doc.add_paragraph("Table S1. Candidate-by-project evidence. Positive and eligible counts refer to BioSamples. Projects marked No were excluded from strict biological support for the stated reason.")
    p.paragraph_format.keep_with_next = True
    rows = [["Candidate", "Project", "Evidence source", "Positive", "Eligible", "Match window", "Two or more", "Strict support"]]
    for r in read_csv("Table_S1_candidate_project_evidence.csv"):
        rows.append(
            [
                r["candidate_label"],
                r["project"],
                r["evidence_source"],
                r["exact_positive_biosamples"],
                r["eligible_rhizosphere_biosamples"],
                r["match_window"],
                r["project_has_two_plus"],
                r["included_in_strict_rhizosphere"],
            ]
        )
    add_table(doc, rows, font_size=7.4)

    p = doc.add_paragraph("Table S2. Number of projects with at least two positive BioSamples after varying the minimum exact-read threshold. PRJNA1294414 is excluded because all runs belonged to one BioSample accession.")
    p.paragraph_format.keep_with_next = True
    rows = [["Candidate", "At least 1 read", "At least 2 reads", "At least 3 reads", "At least 5 reads", "At least 10 reads"]]
    for r in read_csv("Table_S2_read_threshold_sensitivity.csv"):
        rows.append(
            [
                r["candidate_label"],
                r["projects_with_repeat_ge_1_reads"],
                r["projects_with_repeat_ge_2_reads"],
                r["projects_with_repeat_ge_3_reads"],
                r["projects_with_repeat_ge_5_reads"],
                r["projects_with_repeat_ge_10_reads"],
            ]
        )
    add_table(doc, rows)

    p = doc.add_paragraph("Table S3. Exact-positive BioSamples in the four completely reprocessed projects. Relative abundance uses non-chimeric reads as the denominator.")
    p.paragraph_format.keep_with_next = True
    rows = [["Project", "BioSample", "Run", "Candidate", "Matching scope", "Exact reads", "Non-chimeric reads", "Exact abundance"]]
    labels = {
        "75f589d1c98e96ac": "75f589",
        "d1918b1795fed4dc": "d1918b",
        "ab7b614ee54e5a82": "ab7b61",
        "36cbb340d202d9c6": "36cbb3",
    }
    for r in read_csv("exact_positive_samples.csv"):
        if r["stage"] != "postchimera":
            continue
        rows.append(
            [
                r["project"],
                r["sample_accession"],
                r["run_accession"],
                labels.get(r["candidate_id"], r["candidate_id"]),
                r["comparison_scope"].replace("_", " "),
                r["exact_count"],
                r["nonchimera_reads_denominator"],
                f"{float(r['exact_relative_abundance']) * 100:.4f}%",
            ]
        )
    add_table(doc, rows, font_size=7.6)

    p = doc.add_paragraph("Table S4. Consolidated strict rhizosphere support for the four exploratory candidates.")
    p.paragraph_format.keep_with_next = True
    rows = [["Candidate", "Rhizosphere projects", "Rhizosphere BioSamples", "Projects with at least 2 positive BioSamples", "Support tier", "Technical-only project excluded"]]
    for r in read_csv("consolidated_candidate_support.csv"):
        rows.append(
            [
                r["project_count"] if not r["candidate_id"] else {
                    "75f589d1c98e96ac": "75f589",
                    "d1918b1795fed4dc": "d1918b",
                    "ab7b614ee54e5a82": "ab7b61",
                    "36cbb340d202d9c6": "36cbb3",
                }[r["candidate_id"]],
                r["rhizosphere_project_count"],
                r["rhizosphere_positive_biosample_count"],
                r["rhizosphere_projects_with_2plus_samples"],
                r["rhizosphere_support_tier"].replace("_", " "),
                r["technical_only_excluded"],
            ]
        )
    add_table(doc, rows, font_size=7.5)

    p = doc.add_paragraph("Table S5. Selected project-level quality-control values for the four completely reprocessed projects.")
    p.paragraph_format.keep_with_next = True
    rows = [["Project", "Requested/filtered", "Input reads", "Non-chimeric reads", "Median merged/filtered", "Final input retention", "Post-chimera ASVs", "QC status"]]
    for r in read_csv("four_project_quality_control.csv"):
        rows.append(
            [
                r["project"],
                f"{r['samples_requested']}/{r['samples_filtered']}",
                f"{int(r['input_reads']):,}",
                f"{int(r['nonchim_reads']):,}",
                pct(r["median_filtered_to_merged"]),
                pct(r["final_input_retention"]),
                f"{int(r['nonchimera_asvs']):,}",
                r["qc_status"],
            ]
        )
    add_table(doc, rows, font_size=7.4)
    out = OUT / "06_Supplementary_Information" / "Supplementary_Information_SAM.docx"
    props = doc.core_properties
    props.title = "Supplementary Information"
    props.author = ""
    props.last_modified_by = ""
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out)


def verify_limits() -> None:
    text = (SRC / "Manuscript_SAM.md").read_text(encoding="utf-8")
    abstract = re.search(r"## Abstract\s+(.*?)\n\n\*\*Keywords", text, re.S)
    if not abstract:
        raise RuntimeError("Abstract not found")
    clean = re.sub(r"[*_#]", "", abstract.group(1)).strip()
    words = re.findall(r"[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*|[%]", clean)
    if len(words) > 250:
        raise RuntimeError(f"Abstract has {len(words)} words")
    highlights = [
        line[2:].strip()
        for line in (SRC / "Highlights_SAM.md").read_text(encoding="utf-8").splitlines()
        if line.startswith("- ")
    ]
    if not 3 <= len(highlights) <= 5:
        raise RuntimeError("Highlights count must be 3-5")
    for line in highlights:
        if len(line) > 85:
            raise RuntimeError(f"Highlight exceeds 85 characters: {len(line)} {line}")
    print("ABSTRACT_WORDS", len(words))
    print("HIGHLIGHT_LENGTHS", [len(x) for x in highlights])


def main() -> None:
    verify_limits()
    captions = parse_captions(SRC / "Figure_Captions_SAM.md")
    markdown_to_docx(
        SRC / "Manuscript_SAM.md",
        OUT / "01_Manuscript" / "Manuscript_SAM_v0.2.0.docx",
        manuscript=True,
        captions=captions,
    )
    markdown_to_docx(
        SRC / "Title_Page_SAM.md",
        OUT / "02_Title_Page" / "Title_Page_SAM.docx",
        manuscript=False,
    )
    markdown_to_docx(
        SRC / "Cover_Letter_SAM.md",
        OUT / "03_Cover_Letter" / "Cover_Letter_SAM.docx",
        manuscript=False,
    )
    markdown_to_docx(
        SRC / "Highlights_SAM.md",
        OUT / "04_Highlights" / "Highlights_SAM.docx",
        manuscript=False,
    )
    markdown_to_docx(
        SRC / "Author_Declarations_SAM.md",
        OUT / "07_Declarations" / "Author_Declarations_SAM.docx",
        manuscript=False,
    )
    build_supplementary()
    print("BUILT", OUT)


if __name__ == "__main__":
    main()
