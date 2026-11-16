"""Command-line interface for the ASV reproducibility benchmark."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .core import (
    PROJECT_COLUMNS,
    ASV_COLUMNS,
    adjudicate,
    benchmark_summary,
    candidate_results,
    load_inputs,
    presence_tables,
    report_markdown,
    sha256_file,
    write_json,
)


def platform_presence(
    projects: pd.DataFrame,
    project_support: pd.DataFrame,
) -> pd.DataFrame:
    support = project_support.merge(
        projects[
            [
                "project_id",
                "platform_cluster",
                "min_samples_per_supported_project",
            ]
        ],
        on="project_id",
        how="left",
    )
    qualifying = support.loc[
        support["samples_present"]
        >= support["min_samples_per_supported_project"]
    ]
    return (
        qualifying.groupby(["sequence_id", "platform_cluster"], as_index=False)
        .size()
        .rename(columns={"size": "supported_projects"})
        .pivot(
            index="sequence_id",
            columns="platform_cluster",
            values="supported_projects",
        )
        .fillna(0)
        .astype(int)
        .sort_index()
    )


def _output_hash_rows(output_dir: Path, exclude: set[str]) -> list[dict[str, object]]:
    rows = []
    for path in sorted(output_dir.iterdir()):
        if not path.is_file() or path.name in exclude:
            continue
        rows.append(
            {
                "path": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    return rows


def run_benchmark(
    input_dir: Path,
    output_dir: Path,
    seed: int,
    null_replicates: int,
    min_mapping_identity: float,
    overwrite: bool,
) -> dict[str, object]:
    input_dir = input_dir.resolve()
    output_dir = output_dir.resolve()
    if not input_dir.is_dir():
        raise FileNotFoundError(input_dir)
    if null_replicates < 19:
        raise ValueError("--null-replicates must be >= 19")
    if not 0.5 <= min_mapping_identity <= 1.0:
        raise ValueError("--min-mapping-identity must be between 0.5 and 1.0")
    if output_dir.exists() and any(output_dir.iterdir()) and not overwrite:
        raise FileExistsError(
            f"{output_dir} is non-empty; pass --overwrite to replace known outputs"
        )
    output_dir.mkdir(parents=True, exist_ok=True)

    projects, asv, references = load_inputs(input_dir)
    adjudication = adjudicate(
        projects,
        asv,
        references,
        min_mapping_identity=min_mapping_identity,
    )
    adjudication.to_csv(output_dir / "adjudication.csv", index=False)

    candidate_frames: list[pd.DataFrame] = []
    mode_counts: dict[str, dict[str, int]] = {}
    matrix_invariants: dict[str, dict[str, object]] = {}
    for mode in ("exact", "standardized"):
        (
            observations,
            sample_matrix,
            project_support,
            project_matrix,
            _,
        ) = presence_tables(adjudication, mode)
        platform_matrix = platform_presence(projects, project_support)
        observations.to_csv(
            output_dir / f"observations_{mode}.csv", index=False
        )
        sample_matrix.reset_index().to_csv(
            output_dir / f"presence_sample_{mode}.csv", index=False
        )
        project_matrix.reset_index().to_csv(
            output_dir / f"presence_project_{mode}.csv", index=False
        )
        platform_matrix.reset_index().to_csv(
            output_dir / f"presence_platform_{mode}.csv", index=False
        )
        candidates = candidate_results(
            projects,
            adjudication,
            mode,
            null_replicates=null_replicates,
            seed=seed,
        )
        candidate_frames.append(candidates)
        mode_counts[mode] = {
            "observations": int(len(observations)),
            "sample_matrix_units": int(sample_matrix.shape[0]),
            "sample_matrix_samples": int(sample_matrix.shape[1]),
            "sample_matrix_positive_cells": int(
                sample_matrix.to_numpy(dtype=int).sum()
            ),
            "project_matrix_units": int(project_matrix.shape[0]),
            "project_matrix_projects": int(project_matrix.shape[1]),
            "platform_matrix_units": int(platform_matrix.shape[0]),
            "platform_matrix_clusters": int(platform_matrix.shape[1]),
            "candidate_rows": int(len(candidates)),
        }
        matrix_invariants[mode] = {
            "observation_rows_equal_positive_cells": bool(
                len(observations) == int(sample_matrix.to_numpy(dtype=int).sum())
            ),
            "project_matrix_row_sums_equal_observation_groups": bool(
                int(project_matrix.to_numpy(dtype=int).sum()) == len(observations)
            ),
            "all_matrix_values_nonnegative": bool(
                (sample_matrix.to_numpy(dtype=int) >= 0).all()
                and (project_matrix.to_numpy(dtype=int) >= 0).all()
                and (platform_matrix.to_numpy(dtype=int) >= 0).all()
            ),
        }

    candidates = pd.concat(candidate_frames, ignore_index=True)
    candidates.to_csv(output_dir / "candidate_results.csv", index=False)
    summary = benchmark_summary(candidates)
    write_json(output_dir / "benchmark_summary.json", summary)

    status_counts = (
        adjudication["analysis_status"].value_counts().sort_index().to_dict()
    )
    primer_counts = (
        adjudication["primer_evidence"].value_counts().sort_index().to_dict()
    )
    audit = {
        "schema_version": "1.0",
        "package": "asv-repro-benchmark",
        "package_version": __version__,
        "configuration": {
            "seed": seed,
            "null_replicates": null_replicates,
            "min_mapping_identity": min_mapping_identity,
            "supported_cluster_gate": 3,
            "null_alpha": 0.05,
            "bh_q": 0.10,
            "by_q": 0.05,
            "null_statistic": "sample-supported platform clusters",
            "null_a": "positive sample count redistributed across samples with read-depth weights",
            "null_b": "within-project sample support redistributed across sequences",
        },
        "inputs": {
            "projects.csv": sha256_file(input_dir / "projects.csv"),
            "asv_table.csv": sha256_file(input_dir / "asv_table.csv"),
            "reference.fa": sha256_file(input_dir / "reference.fa"),
        },
        "counts": {
            "projects": int(len(projects)),
            "samples": int(
                (
                    asv["project_id"].astype(str)
                    + "::"
                    + asv["sample_id"].astype(str)
                ).nunique()
            ),
            "asv_rows": int(len(asv)),
            "adjudicated_rows": int(len(adjudication)),
            "standardized_rows": int(
                adjudication["analysis_status"].eq("STANDARDIZED").sum()
            ),
            "exact_units": int(
                adjudication["exact_sequence_id"].replace("", pd.NA).nunique()
            ),
            "standardized_units": int(
                adjudication["standardized_sequence_id"]
                .replace("", pd.NA)
                .nunique()
            ),
        },
        "analysis_status": status_counts,
        "primer_evidence": primer_counts,
        "mode_counts": mode_counts,
        "invariants": {
            "row_count_closes": bool(len(asv) == len(adjudication)),
            "matrix_invariants": matrix_invariants,
            "all_statuses_accounted": bool(
                int(sum(status_counts.values())) == len(adjudication)
            ),
        },
    }
    report_text = report_markdown(
        input_dir, summary, candidates, audit
    )
    (output_dir / "report.md").write_text(report_text, encoding="utf-8")
    audit["outputs"] = _output_hash_rows(
        output_dir, exclude={"audit.json", "run_manifest.json"}
    )
    write_json(output_dir / "audit.json", audit)
    manifest = {
        "schema_version": "1.0",
        "package_version": __version__,
        "inputs": audit["inputs"],
        "outputs": audit["outputs"]
        + [
            {
                "path": "audit.json",
                "bytes": (output_dir / "audit.json").stat().st_size,
                "sha256": sha256_file(output_dir / "audit.json"),
            }
        ],
    }
    write_json(output_dir / "run_manifest.json", manifest)
    return {
        "status": "PASS"
        if audit["invariants"]["row_count_closes"]
        and audit["invariants"]["all_statuses_accounted"]
        and all(
            all(value.values())
            for value in audit["invariants"]["matrix_invariants"].values()
        )
        else "FAIL",
        "output_dir": str(output_dir),
        "summary": summary,
        "audit": str(output_dir / "audit.json"),
        "manifest": str(output_dir / "run_manifest.json"),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="asv-repro",
        description="Auditable cross-study ASV reproducibility benchmark",
    )
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    run = subparsers.add_parser("run", help="Run the benchmark")
    run.add_argument("--input", type=Path, required=True)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--seed", type=int, default=20261104)
    run.add_argument("--null-replicates", type=int, default=999)
    run.add_argument(
        "--min-mapping-identity", type=float, default=0.80
    )
    run.add_argument("--overwrite", action="store_true")
    schema = subparsers.add_parser(
        "schema", help="Print the input schema as JSON"
    )
    schema.set_defaults(command="schema")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "schema":
        schema = {
            "projects.csv": {
                "required_columns": PROJECT_COLUMNS,
                "one_row_per": "project_id",
            },
            "asv_table.csv": {
                "required_columns": ASV_COLUMNS,
                "one_row_per": "project_id/sample_id/sequence/reads",
            },
            "reference.fa": {
                "format": "FASTA",
                "alphabet": "ACGTN",
                "record_id": "matches projects.reference_id",
            },
            "coordinates": {
                "window_start": "0-based inclusive",
                "window_end": "0-based exclusive",
            },
        }
        print(json.dumps(schema, indent=2))
        return 0
    try:
        result = run_benchmark(
            input_dir=args.input,
            output_dir=args.output,
            seed=args.seed,
            null_replicates=args.null_replicates,
            min_mapping_identity=args.min_mapping_identity,
            overwrite=args.overwrite,
        )
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
