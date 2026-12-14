#!/usr/bin/env python3
"""Consolidate prior candidate support with the four completed DADA2 projects."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def parse_project_counts(value: object) -> dict[str, int]:
    counts: dict[str, int] = {}
    if pd.isna(value):
        return counts
    for item in str(value).split(";"):
        if ":" not in item:
            continue
        project, count = item.split(":", 1)
        counts[project] = int(count)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prior-summary", type=Path, required=True)
    parser.add_argument("--new-project-summary", type=Path, required=True)
    parser.add_argument("--new-sample-counts", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    prior = pd.read_csv(args.prior_summary)
    new = pd.read_csv(args.new_project_summary)
    new = new.loc[new["stage"].eq("postchimera")].copy()
    sample_counts = pd.read_csv(args.new_sample_counts)

    # PRJNA1294414 has one BioSample across 33 technical runs and failed the
    # final input-retention gate. It is not counted as biological support.
    excluded_projects = {"PRJNA1294414"}
    rows = []
    for record in prior.itertuples(index=False):
        counts = parse_project_counts(
            getattr(record, "project_sample_counts", "")
        )
        prior_projects = set(counts)
        new_projects_added: set[str] = set()

        candidate_new = new.loc[
            new["candidate_id"].eq(record.sequence_id)
        ]
        for item in candidate_new.itertuples(index=False):
            if item.project in excluded_projects:
                continue
            positive = int(item.exact_positive_biosamples)
            if positive <= 0:
                continue
            if item.project not in prior_projects:
                new_projects_added.add(item.project)
            previous = counts.get(item.project, 0)
            counts[item.project] = max(previous, positive)

        project_count = len(counts)
        sample_count = sum(counts.values())
        projects_with_two = sum(value >= 2 for value in counts.values())
        rhizosphere_counts = counts.copy()
        if "PRJNA1499978" in rhizosphere_counts:
            positive_149 = sample_counts.loc[
                sample_counts["project"].eq("PRJNA1499978")
                & sample_counts["stage"].eq("postchimera")
                & sample_counts["candidate_id"].eq(record.sequence_id)
                & sample_counts["exact_count"].gt(0),
                "sample_title",
            ].fillna("").astype(str)
            strict_149 = positive_149.str.contains(
                "rhizosphere",
                case=False,
                regex=False,
            ) & ~positive_149.str.contains(
                "non-rhizosphere",
                case=False,
                regex=False,
            )
            if not strict_149.any():
                rhizosphere_counts.pop("PRJNA1499978", None)

        def support_tier(project_total: int, repeated_total: int) -> str:
            if project_total >= 3 and repeated_total >= 3:
                return "PRIMARY_RECURRENCE"
            if project_total >= 3:
                return "CROSS_PROJECT_DETECTION_ONLY"
            if repeated_total >= 1:
                return "PROJECT_REPEAT_ONLY"
            if project_total >= 1:
                return "SINGLE_PROJECT_DETECTION_ONLY"
            return "NOT_DETECTED"

        rhizosphere_project_count = len(rhizosphere_counts)
        rhizosphere_sample_count = sum(rhizosphere_counts.values())
        rhizosphere_projects_with_two = sum(
            value >= 2 for value in rhizosphere_counts.values()
        )
        rows.append(
            {
                "candidate_id": record.sequence_id,
                "project_count": project_count,
                "positive_biosample_count": sample_count,
                "projects_with_2plus_samples": projects_with_two,
                "projects": ";".join(sorted(counts)),
                "project_sample_counts": ";".join(
                    f"{project}:{counts[project]}" for project in sorted(counts)
                ),
                "new_independent_projects_added": ";".join(
                    sorted(new_projects_added)
                ),
                "support_tier_all_soil_contexts": support_tier(
                    project_count,
                    projects_with_two,
                ),
                "rhizosphere_project_count": rhizosphere_project_count,
                "rhizosphere_positive_biosample_count": rhizosphere_sample_count,
                "rhizosphere_projects_with_2plus_samples": rhizosphere_projects_with_two,
                "rhizosphere_support_tier": support_tier(
                    rhizosphere_project_count,
                    rhizosphere_projects_with_two,
                ),
                "technical_only_excluded": ";".join(sorted(excluded_projects)),
            }
        )

    consolidated = pd.DataFrame(rows)
    consolidated.to_csv(
        args.out_dir / "consolidated_candidate_support.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "status": "PASS",
        "excluded_as_technical_only": sorted(excluded_projects),
        "candidates": consolidated.to_dict(orient="records"),
    }
    (args.out_dir / "consolidated_candidate_support.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(consolidated.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
