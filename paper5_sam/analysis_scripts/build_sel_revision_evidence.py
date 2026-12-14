#!/usr/bin/env python3
"""Build reviewer-facing candidate-by-project evidence tables from saved counts."""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REBUILD = ROOT / "sel_rebuild_20261130"
VALIDATION = ROOT / "sel_external" / "sel_validation_20261129"
PRIOR = (
    ROOT
    / "论文5-ASV复现"
    / "SEL升级_20261124"
    / "candidate_soil_linkage_20261125"
)
OUT = REBUILD / "03_Data_Summary"

CANDIDATES = [
    "75f589d1c98e96ac",
    "ab7b614ee54e5a82",
    "d1918b1795fed4dc",
    "36cbb340d202d9c6",
]
ABBREVIATIONS = {
    "75f589d1c98e96ac": "75f589",
    "ab7b614ee54e5a82": "ab7b61",
    "d1918b1795fed4dc": "d1918b",
    "36cbb340d202d9c6": "36cbb3",
}

# Candidate-scan denominators for prior exact-support projects.
PRIOR_ELIGIBLE = {
    "PRJDB20184": 2,
    "PRJNA1254931": 36,
    "PRJNA782652": 15,
    "PRJNA993418": 11,
}

# For these projects, the completed DADA2 table replaces the preliminary scan.
REPLACE_PRIOR = {"PRJNA1410387", "PRJNA1499978", "PRJNA1512464"}
COMPLETED_DADA2 = REPLACE_PRIOR | {"PRJNA1294414"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def integer_positive(value: str | None) -> int:
    if value is None or str(value).strip() == "":
        return 0
    try:
        return max(0, int(float(value)))
    except ValueError:
        return 0


def collect_sample_counts() -> dict[tuple[str, str, str], list[int]]:
    counts: dict[tuple[str, str, str], list[int]] = defaultdict(list)

    for row in read_csv(PRIOR / "candidate_exact_positive_samples.csv"):
        candidate = row["sequence_id"]
        project = row["project_accession"]
        if project in REPLACE_PRIOR:
            continue
        value = integer_positive(row.get("reads_exact"))
        if value == 0:
            value = integer_positive(row.get("dada2_candidate_count"))
        if value > 0:
            counts[(candidate, project, "prior")].append(value)

    for row in read_csv(REBUILD / "03_Data_Summary" / "exact_positive_samples.csv"):
        if row["stage"] != "postchimera" or row["project"] == "PRJNA1294414":
            continue
        title = (row.get("sample_title") or "").lower()
        if "non-rhizosphere" in title:
            continue
        value = integer_positive(row.get("exact_count"))
        if value > 0:
            counts[(row["candidate_id"], row["project"], "dada2")].append(value)

    return counts


def build_threshold_sensitivity(
    sample_counts: dict[tuple[str, str, str], list[int]],
) -> list[dict[str, str | int]]:
    rows: list[dict[str, str | int]] = []
    for candidate in CANDIDATES:
        by_project: dict[str, list[int]] = defaultdict(list)
        for (cand, project, _source), values in sample_counts.items():
            if cand == candidate:
                by_project[project].extend(values)
        row: dict[str, str | int] = {
            "candidate_id": candidate,
            "candidate_label": ABBREVIATIONS[candidate],
        }
        for threshold in (1, 2, 3, 5, 10):
            repeated = sum(
                sum(value >= threshold for value in values) >= 2
                for values in by_project.values()
            )
            row[f"projects_with_repeat_ge_{threshold}_reads"] = repeated
        rows.append(row)
    return rows


def build_project_evidence() -> list[dict[str, str | int]]:
    positive: dict[tuple[str, str], int] = defaultdict(int)
    source: dict[tuple[str, str], str] = {}
    for row in read_csv(PRIOR / "candidate_cross_project_summary.csv"):
        candidate = row["sequence_id"]
        for item in (row.get("project_sample_counts") or "").split(";"):
            if ":" not in item:
                continue
            project, count = item.split(":", 1)
            positive[(candidate, project)] = integer_positive(count)
            source[(candidate, project)] = "Prior exact-support scan"

    for row in read_csv(VALIDATION / "candidate_scan_final" / "sel_validation_candidate_project_summary.csv"):
        if row["stage"] != "postchimera":
            continue
        key = (row["candidate_id"], row["project"])
        positive[key] = integer_positive(row.get("exact_positive_biosamples"))
        source[key] = "Completed DADA2"

    project_order = [
        "PRJDB20184",
        "PRJNA1254931",
        "PRJNA782652",
        "PRJNA993418",
        "PRJNA1512464",
        "PRJNA1410387",
        "PRJNA1499978",
        "PRJNA1294414",
    ]
    eligible = {
        **PRIOR_ELIGIBLE,
        "PRJNA1512464": 96,
        "PRJNA1410387": 52,
        "PRJNA1499978": 3,
        "PRJNA1294414": 1,
    }

    rows: list[dict[str, str | int]] = []
    for candidate in CANDIDATES:
        for project in project_order:
            key = (candidate, project)
            count = positive.get(key, 0)
            if project == "PRJNA1294414":
                included = "No: technical run"
                window = "Observable 404-bp suffix"
            elif project == "PRJNA1499978" and positive.get(key, 0) > 0:
                included = "No: non-rhizosphere sample"
                window = "Full 407 bp"
            else:
                included = "Yes" if count > 0 else "No exact detection"
                window = "Full 407 bp"
            if project in COMPLETED_DADA2:
                project_source = "Completed DADA2"
            elif count > 0:
                project_source = "Prior exact-support scan"
            else:
                project_source = "Prior scan: not detected"
            rows.append(
                {
                    "candidate_id": candidate,
                    "candidate_label": ABBREVIATIONS[candidate],
                    "project": project,
                    "evidence_source": project_source,
                    "exact_positive_biosamples": count,
                    "eligible_rhizosphere_biosamples": eligible[project],
                    "match_window": window,
                    "project_has_two_plus": "Yes" if count >= 2 else "No",
                    "included_in_strict_rhizosphere": included,
                }
            )
    return rows


def write_csv(path: Path, rows: list[dict[str, str | int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    sample_counts = collect_sample_counts()
    write_csv(
        OUT / "Table_S1_candidate_project_evidence.csv",
        build_project_evidence(),
    )
    write_csv(
        OUT / "Table_S2_read_threshold_sensitivity.csv",
        build_threshold_sensitivity(sample_counts),
    )
    print(OUT / "Table_S1_candidate_project_evidence.csv")
    print(OUT / "Table_S2_read_threshold_sensitivity.csv")


if __name__ == "__main__":
    main()
