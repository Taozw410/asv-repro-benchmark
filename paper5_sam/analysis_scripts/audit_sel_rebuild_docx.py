#!/usr/bin/env python3
"""Structural and hygiene audit for the reconstructed SEL manuscript."""

from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path

from docx import Document
from docx.oxml.ns import qn


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
DOCX = REBUILD / "01_Manuscript" / "Manuscript_SEL_reconstructed.docx"
OUT = REBUILD / "04_QA" / "docx_audit.json"


PATTERNS = {
    "backtick": re.compile(r"`"),
    "chinese": re.compile(r"[\u4e00-\u9fff]"),
    "workspace": re.compile(r"(输出/|脚本/|sel_validation_|sel_external|论文5-ASV复现|AGENTS\.md)"),
    "internal_file": re.compile(r"(analysis_[A-Za-z_]+\.json|asv_table.*\.csv|pipeline\.log)"),
    "placeholder": re.compile(
        r"(\[[^\]]{0,90}\]|\bTBD\b|TODO|FIXME|to be completed|date of submission|placeholder)",
        re.I,
    ),
    "worknote": re.compile(
        r"(should be confirmed|to be checked|author decision|this round|draft version|for internal use)",
        re.I,
    ),
    "old_journal": re.compile(r"(European Journal of Soil Biology|Online Resource)"),
}


def main() -> None:
    document = Document(DOCX)
    paragraphs = [paragraph.text for paragraph in document.paragraphs]
    text = "\n".join(paragraphs)
    with zipfile.ZipFile(DOCX) as archive:
        names = set(archive.namelist())
        document_xml = archive.read("word/document.xml").decode("utf-8", errors="replace")
        custom_xml = (
            archive.read("docProps/custom.xml").decode("utf-8", errors="replace")
            if "docProps/custom.xml" in names
            else ""
        )

    matches: list[dict[str, str]] = []
    for label, pattern in PATTERNS.items():
        for match in pattern.finditer(text):
            matches.append(
                {
                    "category": label,
                    "fragment": match.group(0),
                    "context": text[max(0, match.start() - 40) : match.end() + 40],
                }
            )

    section_audit = []
    for index, section in enumerate(document.sections, start=1):
        sect_pr = section._sectPr
        line_numbering = sect_pr.find(qn("w:lnNumType"))
        footer_xml = section.footer._element.xml
        section_audit.append(
            {
                "section": index,
                "line_numbering": line_numbering is not None,
                "count_by": line_numbering.get(qn("w:countBy"))
                if line_numbering is not None
                else None,
                "start": line_numbering.get(qn("w:start"))
                if line_numbering is not None
                else None,
                "footer_has_page_field": "PAGE" in footer_xml,
            }
        )

    props = document.core_properties
    audit = {
        "file": str(DOCX),
        "word_count": len(text.split()),
        "paragraphs": len(document.paragraphs),
        "tables": len(document.tables),
        "inline_shapes": len(document.inline_shapes),
        "sections": section_audit,
        "comments_present": any(name.startswith("word/comments") for name in names),
        "tracked_insertions": len(re.findall(r"<w:ins(?:\s|>)", document_xml)),
        "tracked_deletions": len(re.findall(r"<w:del(?:\s|>)", document_xml)),
        "custom_properties_present": bool(custom_xml.strip()),
        "core_properties": {
            "title": props.title,
            "author": props.author,
            "last_modified_by": props.last_modified_by,
            "subject": props.subject,
            "comments": props.comments,
            "keywords": props.keywords,
        },
        "hygiene_matches": matches,
        "hygiene_pass": len(matches) == 0,
    }
    audit["structural_pass"] = all(
        section["line_numbering"]
        and section["count_by"] == "1"
        and section["start"] == "1"
        and section["footer_has_page_field"]
        for section in section_audit
    ) and not audit["comments_present"] and audit["tracked_insertions"] == 0 and audit["tracked_deletions"] == 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, ensure_ascii=False, indent=2))
    if not audit["hygiene_pass"] or not audit["structural_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
