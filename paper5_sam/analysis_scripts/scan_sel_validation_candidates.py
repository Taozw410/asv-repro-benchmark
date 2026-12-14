#!/usr/bin/env python3
"""Connect frozen candidate sequences to completed DADA2 projects."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
STAGES = (
    ("prechimera", "asv_table_prechimera.csv"),
    ("postchimera", "asv_table.csv"),
)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    name = ""
    parts: list[str] = []
    for raw_line in path.read_text(encoding="ascii").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name:
                sequences[name] = "".join(parts).upper()
            name = line[1:].split()[0]
            parts = []
        else:
            parts.append(line)
    if name:
        sequences[name] = "".join(parts).upper()
    return sequences


def candidate_queries(
    candidate: str,
    primer_pair: str,
) -> tuple[list[tuple[str, str]], str, int]:
    if primer_pair == "V3V4_341F_805R":
        forward = candidate[3:]
        reverse = reverse_complement(candidate)[:-3]
        return (
            [("forward", forward), ("reverse_complement", reverse)],
            "OBSERVABLE_404BP_SUFFIX",
            3,
        )
    return (
        [
            ("forward", candidate),
            ("reverse_complement", reverse_complement(candidate)),
        ],
        "FULL_407BP",
        0,
    )


def match_sequence_set(
    sequences: list[str],
    queries: list[tuple[str, str]],
) -> dict[str, dict[str, object]]:
    equal_length_indices: dict[int, list[int]] = {}
    for index, sequence in enumerate(sequences):
        equal_length_indices.setdefault(len(sequence), []).append(index)

    result: dict[str, dict[str, object]] = {}
    for orientation, query in queries:
        exact_indices = [
            index for index in equal_length_indices.get(len(query), [])
            if sequences[index] == query
        ]
        containment_indices = [
            index for index, sequence in enumerate(sequences)
            if query in sequence
        ]
        candidate_indices = equal_length_indices.get(len(query), [])
        if candidate_indices:
            matrix = np.frombuffer(
                "".join(sequences[index] for index in candidate_indices).encode("ascii"),
                dtype=np.uint8,
            ).reshape(len(candidate_indices), len(query))
            query_bytes = np.frombuffer(query.encode("ascii"), dtype=np.uint8)
            distances = (matrix != query_bytes[None, :]).sum(axis=1)
            mismatch_one = [
                candidate_indices[position]
                for position in np.flatnonzero(distances == 1)
            ]
            mismatch_two = [
                candidate_indices[position]
                for position in np.flatnonzero(distances == 2)
            ]
        else:
            mismatch_one = []
            mismatch_two = []
        result[orientation] = {
            "query": query,
            "exact": sorted(set(exact_indices) | set(containment_indices)),
            "mismatch_one": mismatch_one,
            "mismatch_two": mismatch_two,
        }
    return result


def taxonomy_label(
    sequence: str,
    taxonomy: pd.DataFrame | None,
) -> str:
    if taxonomy is None or sequence not in taxonomy.index:
        return ""
    row = taxonomy.loc[sequence]
    labels = []
    for rank in ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"):
        value = "" if rank not in row else str(row[rank]).strip()
        if value and value.upper() != "NAN" and value.upper() != "NA":
            labels.append(f"{rank[0]}__{value}")
    return ";".join(labels)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-dir", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--projects", default="")
    args = parser.parse_args()

    base_dir = args.base_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    candidates = read_fasta(args.candidates)
    if len(candidates) != 4 or any(len(sequence) != 407 for sequence in candidates.values()):
        raise ValueError("Expected four frozen 407 bp candidate sequences")

    sample_rows: list[dict[str, object]] = []
    stage_rows: list[dict[str, object]] = []
    project_rows: list[dict[str, object]] = []
    project_audit: list[dict[str, object]] = []
    project_dirs = sorted(
        path for path in (base_dir / "dada2").iterdir()
        if path.is_dir()
        and (
            (path / "project_qc.csv").is_file()
            or (path / "project_qc_stage.csv").is_file()
        )
    )
    requested_projects = {
        value for value in args.projects.split(",") if value
    }
    if requested_projects:
        project_dirs = [
            path for path in project_dirs
            if path.name in requested_projects
        ]

    for project_dir in project_dirs:
        project = project_dir.name
        qc_path = (
            project_dir / "project_qc.csv"
            if (project_dir / "project_qc.csv").is_file()
            else project_dir / "project_qc_stage.csv"
        )
        qc = pd.read_csv(qc_path).iloc[0].to_dict()
        primer_pair = str(qc.get("primer_pair", ""))
        metadata = pd.read_csv(
            base_dir / "projects" / project / "sample_metadata.csv",
            dtype=str,
            encoding="utf-8-sig",
        )
        metadata = metadata.set_index("run_accession", drop=False)
        taxonomy_path = project_dir / "asv_taxonomy.csv"
        taxonomy = (
            pd.read_csv(taxonomy_path, index_col=0, dtype=str)
            if taxonomy_path.is_file()
            else None
        )
        project_audit.append(
            {
                "project": project,
                "primer_pair": primer_pair,
                "samples_requested": int(qc.get("samples_requested", 0)),
                "samples_filtered": int(qc.get("samples_filtered", 0)),
                "genus_annotated_fraction": float(
                    qc.get("genus_annotated_fraction", float("nan"))
                ),
            }
        )

        for stage, filename in STAGES:
            table_path = project_dir / filename
            if not table_path.is_file():
                raise FileNotFoundError(table_path)
            table = pd.read_csv(table_path, index_col=0)
            table.index = table.index.astype(str)
            sequences = [str(sequence).upper() for sequence in table.columns]
            table.columns = sequences
            denominators = table.fillna(0).sum(axis=1).astype(float)

            for candidate_id, candidate in candidates.items():
                queries, comparison_scope, omitted_prefix = candidate_queries(
                    candidate, primer_pair
                )
                matches = match_sequence_set(sequences, queries)
                orientation_results = {}
                for orientation in matches:
                    exact_seqs = [sequences[index] for index in matches[orientation]["exact"]]
                    mismatch_one_seqs = [
                        sequences[index]
                        for index in matches[orientation]["mismatch_one"]
                    ]
                    mismatch_two_seqs = [
                        sequences[index]
                        for index in matches[orientation]["mismatch_two"]
                    ]
                    orientation_results[orientation] = {
                        "exact": table[exact_seqs].sum(axis=1).astype(int)
                        if exact_seqs else pd.Series(0, index=table.index),
                        "one": table[mismatch_one_seqs].sum(axis=1).astype(int)
                        if mismatch_one_seqs else pd.Series(0, index=table.index),
                        "two": table[mismatch_two_seqs].sum(axis=1).astype(int)
                        if mismatch_two_seqs else pd.Series(0, index=table.index),
                        "exact_sequences": exact_seqs,
                        "one_sequences": mismatch_one_seqs,
                        "two_sequences": mismatch_two_seqs,
                    }

                for run_accession in table.index:
                    options = []
                    for orientation, values in orientation_results.items():
                        exact = int(values["exact"].get(run_accession, 0))
                        one = int(values["one"].get(run_accession, 0))
                        two = int(values["two"].get(run_accession, 0))
                        best = 0 if exact else 1 if one else 2 if two else None
                        options.append(
                            (
                                best if best is not None else 99,
                                orientation,
                                exact,
                                one,
                                two,
                                values,
                            )
                        )
                    _, orientation, exact, one, two, values = min(
                        options, key=lambda item: item[0]
                    )
                    denominator = float(denominators.get(run_accession, 0))
                    matched_sequences = (
                        values["exact_sequences"]
                        if exact
                        else values["one_sequences"]
                        if one
                        else values["two_sequences"]
                    )
                    best_category = (
                        "exact" if exact else "one_mismatch" if one
                        else "two_mismatch" if two else "not_detected"
                    )
                    row = {
                        "project": project,
                        "stage": stage,
                        "candidate_id": candidate_id,
                        "run_accession": run_accession,
                        "sample_accession": metadata.at[run_accession, "sample_accession"]
                        if run_accession in metadata.index
                        and "sample_accession" in metadata.columns
                        else "",
                        "comparison_scope": comparison_scope,
                        "omitted_5prime_bases": omitted_prefix,
                        "orientation": orientation,
                        "best_match": best_category,
                        "exact_count": exact,
                        "one_mismatch_count": one,
                        "two_mismatch_count": two,
                        "nonchimera_reads_denominator": int(denominator),
                        "exact_relative_abundance": exact / denominator
                        if denominator
                        else 0.0,
                        "one_or_better_relative_abundance": (exact + one)
                        / denominator
                        if denominator
                        else 0.0,
                        "two_or_better_relative_abundance": (exact + one + two)
                        / denominator
                        if denominator
                        else 0.0,
                        "matched_asvs": ";".join(
                            sequence[:24] + "..." if len(sequence) > 27 else sequence
                            for sequence in matched_sequences[:10]
                        ),
                        "matched_taxonomy": " | ".join(
                            taxonomy_label(sequence, taxonomy)
                            for sequence in matched_sequences[:10]
                        ),
                    }
                    for column in (
                        "crop",
                        "water_context",
                        "region",
                        "country",
                        "sample_title",
                    ):
                        row[column] = (
                            metadata.at[run_accession, column]
                            if run_accession in metadata.index
                            and column in metadata.columns
                            else ""
                        )
                    sample_rows.append(row)

    sample_counts = pd.DataFrame(sample_rows)
    sample_counts.to_csv(
        out_dir / "sel_validation_candidate_sample_counts.csv",
        index=False,
        encoding="utf-8-sig",
    )

    for keys, group in sample_counts.groupby(
        ["project", "stage", "candidate_id", "comparison_scope"],
        sort=True,
    ):
        project, stage, candidate_id, comparison_scope = keys
        exact_rows = group.loc[group["exact_count"] > 0]
        one_rows = group.loc[group["one_mismatch_count"] > 0]
        two_rows = group.loc[group["two_mismatch_count"] > 0]
        project_rows.append(
            {
                "project": project,
                "stage": stage,
                "candidate_id": candidate_id,
                "comparison_scope": comparison_scope,
                "runs": int(group["run_accession"].nunique()),
                "distinct_biosamples": int(
                    group.loc[group["sample_accession"].ne(""), "sample_accession"].nunique()
                ),
                "exact_positive_runs": int(exact_rows["run_accession"].nunique()),
                "exact_positive_biosamples": int(
                    exact_rows.loc[
                        exact_rows["sample_accession"].ne(""), "sample_accession"
                    ].nunique()
                ),
                "one_mismatch_positive_runs": int(
                    one_rows["run_accession"].nunique()
                ),
                "two_mismatch_positive_runs": int(
                    two_rows["run_accession"].nunique()
                ),
                "exact_reads": int(group["exact_count"].sum()),
                "one_mismatch_reads": int(group["one_mismatch_count"].sum()),
                "two_mismatch_reads": int(group["two_mismatch_count"].sum()),
                "max_exact_relative_abundance": float(
                    group["exact_relative_abundance"].max()
                ),
                "max_two_or_better_relative_abundance": float(
                    group["two_or_better_relative_abundance"].max()
                ),
            }
        )
    project_summary = pd.DataFrame(project_rows)
    project_summary.to_csv(
        out_dir / "sel_validation_candidate_project_summary.csv",
        index=False,
        encoding="utf-8-sig",
    )

    for (project, candidate_id), group in project_summary.groupby(
        ["project", "candidate_id"], sort=True
    ):
        pre = group.loc[group["stage"].eq("prechimera")]
        post = group.loc[group["stage"].eq("postchimera")]
        stage_rows.append(
            {
                "project": project,
                "candidate_id": candidate_id,
                "comparison_scope": group["comparison_scope"].iloc[0],
                "pre_exact_positive_runs": int(
                    pre["exact_positive_runs"].sum()
                ),
                "post_exact_positive_runs": int(
                    post["exact_positive_runs"].sum()
                ),
                "pre_one_mismatch_positive_runs": int(
                    pre["one_mismatch_positive_runs"].sum()
                ),
                "post_one_mismatch_positive_runs": int(
                    post["one_mismatch_positive_runs"].sum()
                ),
                "pre_two_mismatch_positive_runs": int(
                    pre["two_mismatch_positive_runs"].sum()
                ),
                "post_two_mismatch_positive_runs": int(
                    post["two_mismatch_positive_runs"].sum()
                ),
            }
        )
    stage_comparison = pd.DataFrame(stage_rows)
    stage_comparison.to_csv(
        out_dir / "sel_validation_candidate_stage_comparison.csv",
        index=False,
        encoding="utf-8-sig",
    )

    audit = {
        "status": "PASS",
        "candidate_count": len(candidates),
        "candidate_ids": list(candidates),
        "projects": project_audit,
        "sample_count_rows": len(sample_counts),
        "project_summary_rows": len(project_summary),
        "stage_comparison_rows": len(stage_comparison),
        "comparison_scopes": {
            "V3V4_338F_806R": "FULL_407BP",
            "V3V4_341F_805R": "OBSERVABLE_404BP_SUFFIX",
        },
        "independence_rule": (
            "Runs are technical observations; project support is reported at "
            "run and BioSample levels separately."
        ),
    }
    (out_dir / "sel_validation_candidate_scan_summary.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(project_summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
