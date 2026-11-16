"""Core adjudication, presence, null-model, and audit routines."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)
IUPAC = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}
PROJECT_COLUMNS = [
    "project_id",
    "platform_cluster",
    "marker",
    "region",
    "reference_id",
    "window_start",
    "window_end",
    "primer_fwd",
    "primer_rev",
    "min_samples_per_supported_project",
]
ASV_COLUMNS = ["project_id", "sample_id", "sequence", "reads"]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha1_id(sequence: str) -> str:
    return hashlib.sha1(sequence.encode("ascii")).hexdigest()[:16]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1].upper()


def iupac_prefix(sequence: str, primer: str) -> bool:
    if not primer or len(sequence) < len(primer):
        return False
    for observed, expected in zip(sequence[: len(primer)], primer):
        allowed = IUPAC.get(expected.upper())
        if allowed is None or observed.upper() not in allowed:
            return False
    return True


def iupac_suffix(sequence: str, primer: str) -> bool:
    if not primer or len(sequence) < len(primer):
        return False
    return iupac_prefix(sequence[-(len(primer)) :], primer)


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    with path.open(encoding="ascii") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            elif name is None:
                raise ValueError("FASTA sequence appears before a header")
            else:
                chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks).upper()
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    for record_id, sequence in records.items():
        if not sequence or set(sequence) - set("ACGTN"):
            raise ValueError(f"Reference {record_id} must contain only ACGTN")
    return records


def load_inputs(input_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, str]]:
    projects = pd.read_csv(input_dir / "projects.csv", dtype=str)
    asv = pd.read_csv(input_dir / "asv_table.csv", dtype=str)
    missing_projects = sorted(set(PROJECT_COLUMNS) - set(projects.columns))
    missing_asv = sorted(set(ASV_COLUMNS) - set(asv.columns))
    if missing_projects:
        raise ValueError(f"projects.csv missing columns: {missing_projects}")
    if missing_asv:
        raise ValueError(f"asv_table.csv missing columns: {missing_asv}")
    projects = projects[PROJECT_COLUMNS].fillna("")
    asv = asv[ASV_COLUMNS].fillna("")
    if projects["project_id"].duplicated().any():
        raise ValueError("project_id must be unique in projects.csv")
    if set(asv["project_id"]) - set(projects["project_id"]):
        unknown = sorted(set(asv["project_id"]) - set(projects["project_id"]))
        raise ValueError(f"Unknown project_id values: {unknown}")
    projects["window_start"] = pd.to_numeric(
        projects["window_start"], errors="raise"
    ).astype(int)
    projects["window_end"] = pd.to_numeric(
        projects["window_end"], errors="raise"
    ).astype(int)
    projects["min_samples_per_supported_project"] = pd.to_numeric(
        projects["min_samples_per_supported_project"], errors="raise"
    ).astype(int)
    if projects["min_samples_per_supported_project"].lt(1).any():
        raise ValueError("min_samples_per_supported_project must be >= 1")
    if projects["window_start"].lt(0).any() or (
        projects["window_end"] <= projects["window_start"]
    ).any():
        raise ValueError("Invalid reference window")
    asv["sequence"] = asv["sequence"].str.upper().str.replace(r"\s+", "", regex=True)
    asv["reads"] = pd.to_numeric(asv["reads"], errors="raise")
    if asv["reads"].lt(0).any():
        raise ValueError("reads must be non-negative")
    references = read_fasta(input_dir / "reference.fa")
    missing_references = sorted(
        set(projects["reference_id"]) - set(references)
    )
    if missing_references:
        raise ValueError(f"Missing reference records: {missing_references}")
    for row in projects.itertuples(index=False):
        reference_length = len(references[row.reference_id])
        if row.window_end > reference_length:
            raise ValueError(
                f"{row.project_id}: window_end exceeds reference length"
            )
    return projects, asv, references


def trim_and_orient(
    sequence: str, primer_fwd: str, primer_rev: str
) -> tuple[str, str, str]:
    sequence = sequence.upper()
    primer_fwd = primer_fwd.upper()
    primer_rev = primer_rev.upper()
    fwd_rc = reverse_complement(primer_fwd) if primer_fwd else ""
    rev_rc = reverse_complement(primer_rev) if primer_rev else ""

    if primer_fwd and primer_rev and iupac_prefix(
        sequence, primer_fwd
    ) and iupac_suffix(sequence, rev_rc):
        return (
            sequence[len(primer_fwd) : len(sequence) - len(primer_rev)],
            "forward",
            "FULL_PAIR_FORWARD",
        )
    if primer_fwd and primer_rev and iupac_prefix(
        sequence, primer_rev
    ) and iupac_suffix(sequence, fwd_rc):
        payload = sequence[len(primer_rev) : len(sequence) - len(primer_fwd)]
        return reverse_complement(payload), "reverse_complement", "FULL_PAIR_REVERSE"
    if primer_fwd and iupac_prefix(sequence, primer_fwd):
        return sequence[len(primer_fwd) :], "forward", "PREFIX_ONLY_FORWARD"
    if primer_rev and iupac_prefix(sequence, primer_rev):
        return (
            reverse_complement(sequence[len(primer_rev) :]),
            "reverse_complement",
            "PREFIX_ONLY_REVERSE",
        )
    return sequence, "unresolved", "NO_PRIMER_MATCH"


def _seed_offsets(query: str, reference: str, k: int = 12) -> list[int]:
    if len(query) < k or len(reference) < k:
        return list(range(max(0, len(reference) - len(query) + 1)))
    offsets: set[int] = set()
    for seed, query_offset in (
        (query[:k], 0),
        (query[-k:], len(query) - k),
    ):
        start = 0
        while True:
            index = reference.find(seed, start)
            if index < 0:
                break
            offset = index - query_offset
            if 0 <= offset <= len(reference) - len(query):
                offsets.add(offset)
            start = index + 1
    if offsets:
        return sorted(offsets)
    return list(range(max(0, len(reference) - len(query) + 1)))


def best_ungapped_mapping(
    query: str, reference: str
) -> tuple[int, int, int, float]:
    if not query or len(query) > len(reference):
        return -1, -1, len(query), 0.0
    best: tuple[int, int, int, float] | None = None
    for start in _seed_offsets(query, reference):
        end = start + len(query)
        mismatches = sum(
            observed != expected
            for observed, expected in zip(query, reference[start:end])
        )
        identity = 1.0 - mismatches / len(query)
        candidate = (mismatches, start, end, identity)
        if best is None or candidate < best:
            best = candidate
    assert best is not None
    mismatches, start, end, identity = best
    return start, end, mismatches, identity


def standardize_sequence(
    payload: str,
    reference: str,
    window_start: int,
    window_end: int,
    primer_orientation: str,
    min_mapping_identity: float = 0.80,
) -> tuple[str | None, dict[str, object]]:
    reverse = reverse_complement(payload)
    forward_map = best_ungapped_mapping(payload, reference)
    reverse_map = best_ungapped_mapping(reverse, reference)
    if primer_orientation in {"forward", "reverse_complement"}:
        # trim_and_orient already returns a forward-oriented payload.
        chosen_orientation = "forward"
        chosen_map = forward_map
    elif forward_map[2] <= reverse_map[2]:
        chosen_orientation = "forward"
        chosen_map = forward_map
    else:
        chosen_orientation = "reverse_complement"
        chosen_map = reverse_map
    start, end, mismatches, identity = chosen_map
    oriented_payload = payload if chosen_orientation == "forward" else reverse
    covers_window = start <= window_start and end >= window_end
    valid = (
        start >= 0
        and identity >= min_mapping_identity
        and covers_window
    )
    standardized = None
    if valid:
        local_start = window_start - start
        local_end = window_end - start
        standardized = oriented_payload[local_start:local_end]
        if len(standardized) != window_end - window_start:
            valid = False
            standardized = None
    metadata = {
        "mapping_start": start,
        "mapping_end": end,
        "mapping_mismatches": mismatches,
        "mapping_identity": identity,
        "mapping_orientation": chosen_orientation,
        "covers_window": covers_window,
        "window_sequence": standardized,
        "standardization_status": "STANDARDIZED" if valid else "EXCLUDED_MAPPING_OR_WINDOW",
    }
    return standardized, metadata


def adjudicate(
    projects: pd.DataFrame,
    asv: pd.DataFrame,
    references: dict[str, str],
    min_mapping_identity: float,
) -> pd.DataFrame:
    metadata = projects.set_index("project_id")
    rows: list[dict[str, object]] = []
    for row in asv.itertuples(index=False):
        project = metadata.loc[row.project_id]
        payload, primer_orientation, primer_evidence = trim_and_orient(
            row.sequence,
            str(project["primer_fwd"]),
            str(project["primer_rev"]),
        )
        standardized, mapping = standardize_sequence(
            payload,
            references[str(project["reference_id"])],
            int(project["window_start"]),
            int(project["window_end"]),
            primer_orientation,
            min_mapping_identity=min_mapping_identity,
        )
        valid_dna = bool(payload) and set(payload) <= set("ACGT")
        status = str(mapping["standardization_status"])
        if not valid_dna:
            status = "EXCLUDED_NON_ACGT"
        rows.append(
            {
                "project_id": row.project_id,
                "sample_id": row.sample_id,
                "raw_sequence_id": sha1_id(row.sequence),
                "reads": float(row.reads),
                "primer_orientation": primer_orientation,
                "primer_evidence": primer_evidence,
                "trimmed_sequence": payload,
                "exact_sequence_id": sha1_id(payload) if valid_dna else "",
                **mapping,
                "standardized_sequence": standardized
                if valid_dna and standardized is not None
                else "",
                "standardized_sequence_id": sha1_id(standardized)
                if valid_dna and standardized is not None
                else "",
                "analysis_status": status,
            }
        )
    return pd.DataFrame(rows)


def presence_tables(
    adjudication: pd.DataFrame,
    mode: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    id_column = f"{mode}_sequence_id"
    sequence_column = (
        "trimmed_sequence" if mode == "exact" else "standardized_sequence"
    )
    valid = adjudication.loc[
        adjudication["analysis_status"].eq("STANDARDIZED")
        if mode == "standardized"
        else adjudication[id_column].ne("")
    ].copy()
    valid = valid.loc[valid["reads"].gt(0)]
    sample_long = (
        valid.groupby(
            [id_column, sequence_column, "project_id", "sample_id"],
            as_index=False,
        )["reads"]
        .sum()
        .rename(columns={id_column: "sequence_id", sequence_column: "sequence"})
    )
    sample_long["sample_key"] = (
        sample_long["project_id"].astype(str)
        + "::"
        + sample_long["sample_id"].astype(str)
    )
    sample_long["present"] = 1
    sample_matrix = (
        sample_long.pivot_table(
            index="sequence_id",
            columns="sample_key",
            values="present",
            aggfunc="max",
            fill_value=0,
        )
        .sort_index()
    )
    project_support = (
        sample_long.groupby(["sequence_id", "project_id"], as_index=False)
        .agg(samples_present=("sample_id", "nunique"), reads=("reads", "sum"))
    )
    project_matrix = (
        project_support.pivot(
            index="sequence_id",
            columns="project_id",
            values="samples_present",
        )
        .fillna(0)
        .astype(int)
        .sort_index()
    )
    metadata = (
        sample_long[["project_id", "sample_id", "sample_key"]]
        .drop_duplicates()
        .merge(
            sample_long.groupby(
                ["project_id", "sample_id", "sample_key"], as_index=False
            )["reads"]
            .sum(),
            on=["project_id", "sample_id", "sample_key"],
            how="left",
        )
    )
    return sample_long, sample_matrix, project_support, project_matrix, metadata


def _qvalues(pvalues: np.ndarray, method: str) -> np.ndarray:
    m = len(pvalues)
    if m == 0:
        return np.array([], dtype=float)
    order = np.argsort(pvalues)
    ranked = pvalues[order] * m / np.arange(1, m + 1)
    if method == "by":
        ranked *= np.sum(1.0 / np.arange(1, m + 1))
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.minimum(ranked, 1.0)
    output = np.empty(m, dtype=float)
    output[order] = ranked
    return output


@dataclass
class NullResult:
    p_null_a: float
    p_null_b: float
    null_a_supported_cluster_mean: float
    null_b_supported_cluster_mean: float


def _supported_clusters(
    sample_indices: Iterable[int],
    sample_project_index: np.ndarray,
    project_min_samples: np.ndarray,
    project_cluster_index: np.ndarray,
) -> int:
    indices = np.fromiter(sample_indices, dtype=int)
    if len(indices) == 0:
        return 0
    project_counts = np.bincount(
        sample_project_index[indices], minlength=len(project_min_samples)
    )
    qualifying = project_counts >= project_min_samples
    return int(np.unique(project_cluster_index[qualifying]).size)


def null_models(
    mode: str,
    adjudication: pd.DataFrame,
    projects: pd.DataFrame,
    null_replicates: int,
    seed: int,
) -> pd.DataFrame:
    sample_long, sample_matrix, _, _, _ = presence_tables(adjudication, mode)
    sample_universe = (
        adjudication[["project_id", "sample_id", "reads"]]
        .groupby(["project_id", "sample_id"], as_index=False)["reads"]
        .sum()
        .reset_index(drop=True)
    )
    sample_universe["sample_key"] = (
        sample_universe["project_id"].astype(str)
        + "::"
        + sample_universe["sample_id"].astype(str)
    )
    sample_key_to_index = {
        value: index for index, value in enumerate(sample_universe["sample_key"])
    }
    sample_matrix = sample_matrix.reindex(
        columns=sample_universe["sample_key"], fill_value=0
    )
    project_metadata = projects.set_index("project_id")
    sample_project_index = (
        sample_universe["project_id"].map(
            {value: index for index, value in enumerate(project_metadata.index)}
        )
        .to_numpy(dtype=int)
    )
    project_min_samples = project_metadata[
        "min_samples_per_supported_project"
    ].to_numpy(dtype=int)
    cluster_values = project_metadata["platform_cluster"].to_numpy()
    cluster_index = {
        value: index for index, value in enumerate(pd.unique(cluster_values))
    }
    project_cluster_index = np.array(
        [cluster_index[value] for value in cluster_values], dtype=int
    )
    sample_weights = np.log1p(sample_universe["reads"].astype(float).to_numpy())
    sample_weights = sample_weights / sample_weights.sum()
    unit_ids = sample_matrix.index.tolist()
    observed_indices = {
        unit_id: group["sample_key"]
        .map(sample_key_to_index)
        .to_numpy(dtype=int)
        for unit_id, group in sample_long.groupby("sequence_id", sort=False)
    }
    total_positive_samples = np.array(
        [len(observed_indices[unit_id]) for unit_id in unit_ids], dtype=int
    )
    observed_clusters = np.array(
        [
            _supported_clusters(
                observed_indices[unit_id],
                sample_project_index,
                project_min_samples,
                project_cluster_index,
            )
            for unit_id in unit_ids
        ],
        dtype=int,
    )
    project_sample_matrix_indices = [
        np.flatnonzero(
            sample_universe["project_id"].eq(project_id).to_numpy()
        )
        for project_id in project_metadata.index
    ]
    matrix = sample_matrix.to_numpy(dtype=np.int8)
    rng = np.random.default_rng(seed)
    null_a_statistics = np.zeros((len(unit_ids), null_replicates), dtype=int)
    null_b_statistics = np.zeros((len(unit_ids), null_replicates), dtype=int)
    for replicate in range(null_replicates):
        for unit_index, support_count in enumerate(total_positive_samples):
            selected = rng.choice(
                len(sample_universe),
                size=support_count,
                replace=False,
                p=sample_weights,
            )
            null_a_statistics[unit_index, replicate] = _supported_clusters(
                selected,
                sample_project_index,
                project_min_samples,
                project_cluster_index,
            )
        null_b_matrix = np.zeros_like(matrix)
        for project_indices in project_sample_matrix_indices:
            if len(project_indices) == 0:
                continue
            counts = matrix[:, project_indices].sum(axis=1)
            permuted_counts = rng.permutation(counts)
            for unit_index, count in enumerate(permuted_counts):
                if count <= 0:
                    continue
                selected_columns = rng.choice(
                    project_indices,
                    size=min(int(count), len(project_indices)),
                    replace=False,
                )
                null_b_matrix[unit_index, selected_columns] = 1
        for unit_index in range(len(unit_ids)):
            selected = np.flatnonzero(null_b_matrix[unit_index])
            null_b_statistics[unit_index, replicate] = _supported_clusters(
                selected,
                sample_project_index,
                project_min_samples,
                project_cluster_index,
            )
    rows: list[dict[str, object]] = []
    for unit_index, unit_id in enumerate(unit_ids):
        p_a = (
            1
            + int(
                (
                    null_a_statistics[unit_index]
                    >= observed_clusters[unit_index]
                ).sum()
            )
        ) / (null_replicates + 1)
        p_b = (
            1
            + int(
                (
                    null_b_statistics[unit_index]
                    >= observed_clusters[unit_index]
                ).sum()
            )
        ) / (null_replicates + 1)
        rows.append(
            {
                "unit_type": mode,
                "unit_id": unit_id,
                "observed_supported_clusters": int(observed_clusters[unit_index]),
                "p_null_a": p_a,
                "p_null_b": p_b,
                "null_a_supported_cluster_mean": float(
                    null_a_statistics[unit_index].mean()
                ),
                "null_b_supported_cluster_mean": float(
                    null_b_statistics[unit_index].mean()
                ),
            }
        )
    result = pd.DataFrame(rows)
    if not result.empty:
        result["p_combined"] = result[
            ["p_null_a", "p_null_b"]
        ].max(axis=1)
        result["q_bh"] = _qvalues(result["p_combined"].to_numpy(), "bh")
        result["q_by"] = _qvalues(result["p_combined"].to_numpy(), "by")
    return result


def candidate_results(
    projects: pd.DataFrame,
    adjudication: pd.DataFrame,
    mode: str,
    null_replicates: int,
    seed: int,
) -> pd.DataFrame:
    _, _, _, project_matrix, _ = presence_tables(adjudication, mode)
    metadata = projects.set_index("project_id")
    sample_long, _, project_support, _, _ = presence_tables(adjudication, mode)
    summary_rows: list[dict[str, object]] = []
    project_support_lookup = {
        unit_id: group.set_index("project_id")
        for unit_id, group in project_support.groupby("sequence_id")
    }
    sequence_lookup = (
        sample_long.drop_duplicates("sequence_id")
        .set_index("sequence_id")["sequence"]
        .to_dict()
    )
    for unit_id in project_matrix.index:
        support = project_support_lookup[unit_id]
        any_projects = support.index.tolist()
        any_clusters = metadata.loc[any_projects, "platform_cluster"].nunique()
        qualifying = support.loc[
            support["samples_present"]
            >= support.index.map(
                metadata["min_samples_per_supported_project"]
            )
        ]
        qualifying_projects = qualifying.index.tolist()
        qualifying_clusters = metadata.loc[
            qualifying_projects, "platform_cluster"
        ].nunique()
        summary_rows.append(
            {
                "unit_type": mode,
                "unit_id": unit_id,
                "sequence": sequence_lookup[unit_id],
                "samples_present": int(sample_long.loc[
                    sample_long["sequence_id"].eq(unit_id), "sample_id"
                ].nunique()),
                "projects_any": len(any_projects),
                "clusters_any": int(any_clusters),
                "supported_projects": len(qualifying_projects),
                "supported_clusters": int(qualifying_clusters),
                "supported_project_ids": ";".join(sorted(qualifying_projects)),
                "supported_cluster_ids": ";".join(
                    sorted(
                        metadata.loc[qualifying_projects, "platform_cluster"]
                        .unique()
                        .tolist()
                    )
                ),
            }
        )
    result = pd.DataFrame(summary_rows)
    if result.empty:
        return result
    nulls = null_models(
        mode,
        adjudication,
        projects,
        null_replicates=null_replicates,
        seed=seed,
    )
    result = result.merge(nulls, on=["unit_type", "unit_id"], how="left")
    result["passes_sample_gate"] = result["supported_clusters"].ge(3)
    result["passes_null_a"] = result["p_null_a"].le(0.05)
    result["passes_null_b"] = result["p_null_b"].le(0.05)
    result["passes_bh"] = result["q_bh"].le(0.10)
    result["passes_by"] = result["q_by"].le(0.05)
    result["decision"] = np.select(
        [
            result[["passes_sample_gate", "passes_null_a", "passes_null_b"]]
            .all(axis=1)
            & result[["passes_bh", "passes_by"]].all(axis=1),
            result[["passes_sample_gate", "passes_null_a", "passes_null_b"]]
            .all(axis=1),
        ],
        ["STABLE_CANDIDATE", "NOMINAL_CANDIDATE"],
        default="NOT_STABLE",
    )
    return result.sort_values(
        ["decision", "supported_clusters", "supported_projects", "unit_id"],
        ascending=[True, False, False, True],
    )


def benchmark_summary(candidates: pd.DataFrame) -> dict[str, dict[str, int]]:
    summary: dict[str, dict[str, int]] = {}
    for mode, group in candidates.groupby("unit_type", sort=True):
        summary[mode] = {
            "sequences": int(len(group)),
            "naive_projects_ge3": int(group["projects_any"].ge(3).sum()),
            "platform_independent_ge3": int(group["clusters_any"].ge(3).sum()),
            "sample_supported_k3": int(group["supported_clusters"].ge(3).sum()),
            "null_a_p05": int(
                group["supported_clusters"].ge(3).mul(group["passes_null_a"]).sum()
            ),
            "null_ab_p05": int(
                group["supported_clusters"]
                .ge(3)
                .mul(group["passes_null_a"] & group["passes_null_b"])
                .sum()
            ),
            "bh_q10": int(
                group["supported_clusters"]
                .ge(3)
                .mul(
                    group["passes_null_a"]
                    & group["passes_null_b"]
                    & group["passes_bh"]
                )
                .sum()
            ),
            "by_q05": int(
                group["supported_clusters"]
                .ge(3)
                .mul(
                    group["passes_null_a"]
                    & group["passes_null_b"]
                    & group["passes_bh"]
                    & group["passes_by"]
                )
                .sum()
            ),
            "stable_candidates": int(group["decision"].eq("STABLE_CANDIDATE").sum()),
            "nominal_candidates": int(
                group["decision"].eq("NOMINAL_CANDIDATE").sum()
            ),
        }
    return summary


def report_markdown(
    input_dir: Path,
    summary: dict[str, dict[str, int]],
    candidates: pd.DataFrame,
    audit: dict[str, object],
) -> str:
    stable = candidates.loc[
        candidates["decision"].eq("STABLE_CANDIDATE"),
        ["unit_type", "unit_id", "supported_projects", "supported_clusters"],
    ]
    lines = [
        "# ASV reproducibility benchmark report",
        "",
        f"Input: {input_dir}",
        "",
        "This report is design-conditional. It does not estimate prevalence, "
        "absolute abundance, function, or diagnostic utility.",
        "",
        "## Candidate attrition",
        "",
        "| Unit | Sequences | Projects ≥3 | Clusters ≥3 | Sample-supported ≥3 | Null A | Null A+B | BH q≤0.10 | BY q≤0.05 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for mode, values in summary.items():
        lines.append(
            "| {mode} | {sequences} | {naive_projects_ge3} | "
            "{platform_independent_ge3} | {sample_supported_k3} | "
            "{null_a_p05} | {null_ab_p05} | {bh_q10} | {by_q05} |".format(
                mode=mode, **values
            )
        )
    lines.extend(
        [
            "",
            "## Stable candidates",
            "",
        ]
    )
    if stable.empty:
        lines.append("No sequence passed the frozen stability gate.")
    else:
        lines.append("| Unit | Sequence ID | Projects | Clusters |")
        lines.append("| --- | --- | ---: | ---: |")
        for row in stable.itertuples(index=False):
            lines.append(
                f"| {row.unit_type} | {row.unit_id} | "
                f"{row.supported_projects} | {row.supported_clusters} |"
            )
    lines.extend(
        [
            "",
            "## Audit invariants",
            "",
            f"- Input ASV rows: {audit['counts']['asv_rows']}",
            f"- Adjudicated rows: {audit['counts']['adjudicated_rows']}",
            f"- Standardized rows: {audit['counts']['standardized_rows']}",
            f"- Null replicates: {audit['configuration']['null_replicates']}",
            f"- Seed: {audit['configuration']['seed']}",
            "",
            "Unmapped sequences and unresolved inputs remain exclusions; they are "
            "not negative ecological observations.",
            "",
        ]
    )
    return "\n".join(lines)


def write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
