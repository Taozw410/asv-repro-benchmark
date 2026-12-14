#!/usr/bin/env python3
"""Audit the SEL title page and cover letter DOCX files."""

from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path

from docx import Document


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
DOCUMENTS = [
    REBUILD / "Title_Page" / "Title_Page_SEL.docx",
    REBUILD / "Cover_Letter" / "Cover_Letter_SEL.docx",
    REBUILD / "03_Highlights" / "Highlights_SEL.docx",
]
OUT = REBUILD / "04_QA" / "frontmatter_audit.json"

PATTERNS = {
    "backtick": re.compile(r"`"),
    "chinese": re.compile(r"[\u4e00-\u9fff]"),
    "workspace": re.compile(r"(D:\\|输出/|脚本/|sel_rebuild_|AGENTS\.md)"),
    "placeholder": re.compile(
        r"(\[[^\]]{0,90}\]|\bTBD\b|TODO|FIXME|to be completed|"
        r"date of submission|placeholder|AUTHOR_INPUT_NEEDED)",
        re.I,
    ),
}


def audit_document(path: Path) -> dict:
    document = Document(path)
    text = "\n".join(paragraph.text for paragraph in document.paragraphs)
    with zipfile.ZipFile(path) as archive:
        names = set(archive.namelist())
        document_xml = archive.read("word/document.xml").decode(
            "utf-8", errors="replace"
        )
        custom_xml = (
            archive.read("docProps/custom.xml").decode("utf-8", errors="replace")
            if "docProps/custom.xml" in names
            else ""
        )
    matches = []
    for category, pattern in PATTERNS.items():
        for match in pattern.finditer(text):
            matches.append(
                {
                    "category": category,
                    "fragment": match.group(0),
                    "context": text[
                        max(0, match.start() - 40) : match.end() + 40
                    ],
                }
            )
    props = document.core_properties
    return {
        "file": str(path),
        "paragraphs": len(document.paragraphs),
        "word_count": len(text.split()),
        "comments_present": any(name.startswith("word/comments") for name in names),
        "tracked_insertions": len(re.findall(r"<w:ins(?:\s|>)", document_xml)),
        "tracked_deletions": len(re.findall(r"<w:del(?:\s|>)", document_xml)),
        "custom_properties_present": bool(custom_xml.strip()),
        "last_modified_by": props.last_modified_by,
        "hygiene_matches": matches,
        "pass": (
            len(matches) == 0
            and not any(name.startswith("word/comments") for name in names)
            and len(re.findall(r"<w:ins(?:\s|>)", document_xml)) == 0
            and len(re.findall(r"<w:del(?:\s|>)", document_xml)) == 0
            and not bool(custom_xml.strip())
            and not props.last_modified_by
        ),
    }


def main() -> None:
    results = [audit_document(path) for path in DOCUMENTS]
    OUT.write_text(
        json.dumps(results, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    if not all(item["pass"] for item in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
