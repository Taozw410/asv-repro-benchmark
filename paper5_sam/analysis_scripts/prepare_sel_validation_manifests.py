#!/usr/bin/env python3
"""Normalize ENA run metadata for the four frozen SEL validation projects."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "sel_external" / "sel_validation_20261129"
META = BASE / "metadata"


def select_rows(project: str, frame: pd.DataFrame) -> pd.DataFrame:
    text = (
        frame["description"].fillna("")
        + " "
        + frame["experiment_title"].fillna("")
        + " "
        + frame["sample_title"].fillna("")
    ).str.lower()
    if project == "PRJNA1512464":
        selected = frame[text.str.contains("16s", regex=False)]
    elif project == "PRJNA1499978":
        selected = frame[text.str.contains("16s", regex=False)]
    else:
        selected = frame.copy()
    selected = selected[~text.loc[selected.index].str.contains("18s|its", regex=True)]
    if selected.empty:
        raise ValueError(f"No eligible rows for {project}")
    if selected["run_accession"].duplicated().any():
        raise ValueError(f"Duplicate run accessions for {project}")
    return selected.sort_values("run_accession").reset_index(drop=True)


def parse_design(project: str, row: pd.Series) -> dict[str, str]:
    title = str(row.get("experiment_title", ""))
    result = {
        "project_accession": project,
        "run_accession": str(row["run_accession"]),
        "sample_accession": str(row["sample_accession"]),
        "sample_title": str(row.get("sample_title", "")),
        "experiment_title": title,
        "country": str(row.get("country", "")),
        "collection_date": str(row.get("collection_date", "")),
        "instrument_model": str(row.get("instrument_model", "")),
        "read_count": str(row.get("read_count", "")),
        "base_count": str(row.get("base_count", "")),
        "crop": "rice",
        "marker": "16S",
        "region": "V3-V4",
    }
    if project == "PRJNA1512464":
        tokens = title.split()
        suffix = tokens[-1] if tokens else ""
        result.update(
            {
                "year": re.search(r"\bY([12])\b", title).group(1)
                if re.search(r"\bY([12])\b", title)
                else "",
                "stage_code": next(
                    (
                        value
                        for value in ("BOT", "TIL", "MAT", "JOI")
                        if f"-{value}-" in title
                    ),
                    "",
                ),
                "site_code": next(
                    (
                        value
                        for value in ("JLY", "NJ")
                        if f"-{value}-" in title
                    ),
                    "",
                ),
                "biochar": "yes" if "-BC-" in title else "no" if "-NonBC-" in title else "",
                "replicate": re.search(r"Rep([0-9]+)$", suffix).group(1)
                if re.search(r"Rep([0-9]+)$", suffix)
                else "",
                "water_context": "rice paddy",
            }
        )
    elif project == "PRJNA1410387":
        result["water_context"] = "rice field; regime not explicit"
    elif project == "PRJNA1294414":
        result["water_context"] = "intermittent flooding/drying study"
        result["biological_sample_id"] = str(row["sample_accession"])
        result["sample_independence_note"] = (
            "33 technical sequencing runs share one BioSample; do not count as 33 biological samples"
        )
    elif project == "PRJNA1499978":
        if "LCRS" in title:
            compartment = "rhizosphere"
        elif "LCNRS" in title:
            compartment = "non-rhizosphere"
        elif "LCSS" in title:
            compartment = "surface_soil"
        else:
            compartment = ""
        result.update(
            {
                "compartment": compartment,
                "season": "planting" if "Planting" in title else "fallow" if "Fallow" in title else "",
                "water_context": "flooded paddy",
            }
        )
    return result


def main() -> int:
    summary = {}
    all_manifests = []
    for project in (
        "PRJNA1512464",
        "PRJNA1410387",
        "PRJNA1294414",
        "PRJNA1499978",
    ):
        frame = pd.read_csv(
            META / f"{project}.ena.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        selected = select_rows(project, frame)
        rows = [parse_design(project, row) for _, row in selected.iterrows()]
        manifest = pd.DataFrame(rows)
        project_dir = BASE / "projects" / project
        raw_dir = project_dir / "raw"
        raw_dir.mkdir(parents=True, exist_ok=True)
        manifest.to_csv(
            project_dir / "sample_metadata.csv",
            index=False,
            encoding="utf-8-sig",
        )

        expected_rows = []
        config_lines = []
        for row in selected.itertuples(index=False):
            urls = [value for value in str(row.fastq_ftp).split(";") if value]
            md5s = [value for value in str(row.fastq_md5).split(";") if value]
            sizes = [value for value in str(row.fastq_bytes).split(";") if value]
            if not (len(urls) == len(md5s) == len(sizes) == 2):
                raise ValueError(f"Incomplete paired URL/MD5/size for {row.run_accession}")
            for mate, (url, md5, size) in enumerate(zip(urls, md5s, sizes), start=1):
                filename = f"{row.run_accession}_{mate}.fastq.gz"
                https_url = "https://" + url.removeprefix("ftp://")
                config_lines.append(f'url = "{https_url}"')
                expected_rows.append(
                    {
                        "project_accession": project,
                        "run_accession": row.run_accession,
                        "mate": mate,
                        "filename": filename,
                        "bytes": int(size),
                        "md5": md5.lower(),
                        "url": https_url,
                    }
                )
        expected = pd.DataFrame(expected_rows)
        expected.to_csv(
            project_dir / "expected_fastq.csv",
            index=False,
            encoding="utf-8-sig",
        )
        with (project_dir / "curl_config.txt").open(
            "w", encoding="ascii", newline="\n"
        ) as handle:
            handle.write("\n".join(config_lines) + "\n")

        all_manifests.append(manifest)
        summary[project] = {
            "eligible_runs": int(len(manifest)),
            "unique_sample_accessions": int(
                manifest["sample_accession"].nunique()
            ),
            "paired_fastq_files": int(len(expected)),
            "compressed_gb": round(expected["bytes"].sum() / 1e9, 3),
            "regions": sorted(manifest["region"].unique().tolist()),
            "sample_independence_note": (
                "technical runs share one BioSample"
                if project == "PRJNA1294414"
                else "one BioSample per run"
            ),
        }
    combined = pd.concat(all_manifests, ignore_index=True)
    combined.to_csv(
        BASE / "all_selected_runs.csv",
        index=False,
        encoding="utf-8-sig",
    )
    (BASE / "manifest_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    lines = [
        "# SEL validation run manifests",
        "",
        "The four projects were frozen from the existing search audit.",
        "Only 16S runs were selected; ITS/18S libraries were excluded.",
        "",
        "| Project | Eligible runs | Unique BioSamples | FASTQ files | Compressed GB |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    lines.extend(
        "| {project} | {eligible_runs} | {unique_sample_accessions} | "
        "{paired_fastq_files} | {compressed_gb} |".format(project=project, **item)
        for project, item in summary.items()
    )
    lines.extend(
        [
            "",
            "PRJNA1294414 warning: all 33 runs map to SAMN50096470. "
            "They are sequencing-run replicates, not 33 biological samples.",
            "",
        ]
    )
    (BASE / "RUN_MANIFEST_README.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
