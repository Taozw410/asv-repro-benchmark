#!/usr/bin/env python3
from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path

from docx import Document

PACKAGE = Path(__file__).resolve().parents[1]
PKG = PACKAGE / "built_submission"
QA = PACKAGE / "qa"

SUBMISSION_DIRS = [
    "01_Manuscript",
    "02_Title_Page",
    "03_Cover_Letter",
    "04_Highlights",
    "06_Supplementary_Information",
    "07_Declarations",
]


def docx_text(path: Path) -> str:
    doc = Document(path)
    parts = [p.text for p in doc.paragraphs]
    for table in doc.tables:
        for row in table.rows:
            parts.extend(cell.text for cell in row.cells)
    return "\n".join(parts)


def inspect_docx(path: Path) -> dict:
    with zipfile.ZipFile(path) as zf:
        names = zf.namelist()
        xml = "\n".join(
            zf.read(n).decode("utf-8", errors="ignore")
            for n in names
            if n.startswith("word/") and n.endswith(".xml")
        )
        footer_text = "\n".join(
            zf.read(n).decode("utf-8", errors="ignore")
            for n in names
            if n.startswith("word/footer") and n.endswith(".xml")
        )
        doc_xml = zf.read("word/document.xml").decode("utf-8", errors="ignore")
        custom = [n for n in names if n.startswith("docProps/custom")]
    return {
        "comments": any(n.startswith("word/comments") for n in names),
        "tracked_insertions": len(re.findall(r"<w:ins\b", xml)),
        "tracked_deletions": len(re.findall(r"<w:del\b", xml)),
        "custom_properties": bool(custom),
        "line_number_sections": len(re.findall(r"<w:lnNumType\b", doc_xml)),
        "sections": len(re.findall(r"<w:sectPr\b", doc_xml)),
        "has_page_field": " PAGE " in footer_text or "PAGE" in footer_text,
    }


def main() -> None:
    reports: list[dict] = []
    errors: list[str] = []
    all_texts: dict[str, str] = {}
    files = sorted(
        p
        for d in SUBMISSION_DIRS
        for p in (PKG / d).glob("*.docx")
        if not (d == "01_Manuscript" and p.name == "Manuscript_SAM.docx")
    )
    forbidden_patterns = {
        "backtick": re.compile(r"`"),
        "chinese": re.compile(r"[\u4e00-\u9fff]"),
        "workspace_path": re.compile(r"D:\\CodexWork|/CodexWork|输出/|脚本/|AGENTS\.md"),
        "old_journal": re.compile(r"Soil Ecology Letters|EJSB|Environmental Journal of Soil Biology|Applied Soil Ecology"),
        "old_code_url": re.compile(r"gitee\.com", re.I),
        "placeholder": re.compile(r"\[[^\]]{0,90}\]|\bTBD\b|TODO|FIXME|AUTHOR_INPUT_NEEDED|to be completed|date of submission", re.I),
        "worknote": re.compile(r"should be confirmed|to be checked|author decision|this round|draft version|for internal use", re.I),
        "markdown_rule": re.compile(r"\*\*Table|\*[^*]+\*"),
    }
    for path in files:
        text = docx_text(path)
        rel = path.relative_to(PKG).as_posix()
        all_texts[rel] = text
        hits: list[dict] = []
        for name, pattern in forbidden_patterns.items():
            for match in pattern.finditer(text):
                hits.append(
                    {
                        "type": name,
                        "text": match.group(0)[:120],
                        "context": text[max(0, match.start() - 60) : match.end() + 60].replace("\n", " "),
                    }
                )
        structural = inspect_docx(path)
        if structural["comments"]:
            errors.append(f"{rel}: comments present")
        if structural["tracked_insertions"] or structural["tracked_deletions"]:
            errors.append(f"{rel}: tracked changes present")
        if structural["custom_properties"]:
            errors.append(f"{rel}: custom properties present")
        if hits:
            errors.extend(f"{rel}: {h['type']} -> {h['text']}" for h in hits)
        reports.append(
            {
                "file": rel,
                "bytes": path.stat().st_size,
                "paragraphs": len(Document(path).paragraphs),
                "tables": len(Document(path).tables),
                "forbidden_hits": hits,
                "structure": structural,
            }
        )

    manuscript_key = "01_Manuscript/Manuscript_SAM_v0.2.0.docx"
    manuscript = all_texts[manuscript_key]
    abstract = re.search(r"Abstract\s+(.*?)\s+Keywords:", manuscript, re.S)
    if not abstract:
        errors.append("Could not parse abstract from manuscript DOCX")
        abstract_words = -1
    else:
        abstract_words = len(re.findall(r"[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*|%", abstract.group(1)))
        if abstract_words > 250:
            errors.append(f"Abstract exceeds 250 words: {abstract_words}")

    before_refs, refs = manuscript.split("\nReferences\n", 1)
    ref_entries = [x.strip() for x in refs.split("\n") if x.strip() and "https://doi.org/" in x]
    missing_in_text: list[str] = []
    missing_doi: list[str] = []
    for entry in ref_entries:
        surname = entry.split(",", 1)[0].strip()
        if surname not in before_refs:
            missing_in_text.append(surname)
        if "https://doi.org/" not in entry:
            missing_doi.append(surname)
    if missing_in_text:
        errors.append("References not cited in body: " + ", ".join(missing_in_text))
    if missing_doi:
        errors.append("References missing DOI: " + ", ".join(missing_doi))

    manuscript_meta = next(
        r for r in reports if r["file"] == manuscript_key
    )["structure"]
    if manuscript_meta["line_number_sections"] != manuscript_meta["sections"]:
        errors.append("Line numbering does not cover every manuscript section")
    if not manuscript_meta["has_page_field"]:
        errors.append("Manuscript footer lacks PAGE field")

    highlights_doc = Document(PKG / "04_Highlights" / "Highlights_SAM.docx")
    bullet_lines = [
        p.text.strip()
        for p in highlights_doc.paragraphs[1:]
        if p.text.strip()
    ]
    if not 3 <= len(bullet_lines) <= 5:
        errors.append(f"Highlights count is {len(bullet_lines)}")
    for line in bullet_lines:
        if len(line) > 85:
            errors.append(f"Highlight exceeds 85 characters: {len(line)}")

    cover = all_texts["03_Cover_Letter/Cover_Letter_SAM.docx"]
    for phrase in ("funding", "competing interest", "suggested reviewer", "opposed reviewer"):
        if phrase in cover.lower():
            errors.append(f"Cover letter contains excluded phrase: {phrase}")

    report = {
        "submission_docx_count": len(reports),
        "abstract_words": abstract_words,
        "highlight_count": len(bullet_lines),
        "highlight_lengths": [len(x) for x in bullet_lines],
        "reference_entries": len(ref_entries),
        "references_not_cited_in_body": missing_in_text,
        "references_missing_doi": missing_doi,
        "errors": errors,
        "files": reports,
    }
    QA.mkdir(parents=True, exist_ok=True)
    (QA / "SAM_Submission_Hygiene_Audit.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# SAM submission hygiene audit",
        "",
        f"- Submission DOCX files audited: {len(reports)}",
        f"- Abstract words: {abstract_words}",
        f"- Highlights: {len(bullet_lines)}; lengths {report['highlight_lengths']}",
        f"- Reference entries with DOI: {len(ref_entries)}",
        f"- References not cited in body: {len(missing_in_text)}",
        f"- Audit errors: {len(errors)}",
        "",
        "## Files",
        "",
    ]
    for item in reports:
        lines.append(
            f"- {item['file']}: {item['bytes']} bytes, {item['paragraphs']} paragraphs, {item['tables']} tables, forbidden hits {len(item['forbidden_hits'])}"
        )
    lines += ["", "## Errors", ""]
    lines.extend(f"- {e}" for e in errors) if errors else lines.append("- None")
    (QA / "SAM_Submission_Hygiene_Audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"errors": len(errors), "abstract_words": abstract_words, "highlights": len(bullet_lines)}, ensure_ascii=False))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
