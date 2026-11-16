#!/usr/bin/env python3
"""Create deterministic positive and negative benchmark examples."""

from __future__ import annotations

import csv
import random
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
PRIMER_FWD = "AGAGTTTGATCCTGGCTCAG"
PRIMER_REV = "GGACTACAGGGGTATCTAAT"
TRANS = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(TRANS)[::-1]


def random_dna(length: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def mutate(sequence: str, positions: list[int], bases: list[str]) -> str:
    chars = list(sequence)
    for position, base in zip(positions, bases):
        current = chars[position]
        if current == base:
            base = "ACGT"[("ACGT".index(base) + 1) % 4]
        chars[position] = base
    return "".join(chars)


def build_reference() -> str:
    rng = random.Random(20261104)
    reference = list(random_dna(260, rng))
    reference[30:50] = PRIMER_FWD
    reference[210:230] = reverse_complement(PRIMER_REV)
    return "".join(reference)


def write_projects(path: Path, project_count: int = 3) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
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
    rows = []
    for index in range(1, project_count + 1):
        rows.append(
            {
                "project_id": f"P{index}",
                "platform_cluster": f"C{index}",
                "marker": "16S",
                "region": "toy_region",
                "reference_id": "toy_ref",
                "window_start": 70,
                "window_end": 170,
                "primer_fwd": PRIMER_FWD,
                "primer_rev": PRIMER_REV,
                "min_samples_per_supported_project": 2,
            }
        )
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def amplicon(reference: str) -> str:
    return reference[30:230]


def reverse_amplicon(reference: str) -> str:
    return reverse_complement(amplicon(reference))


def make_case(name: str, positive: bool) -> None:
    case_dir = EXAMPLES / name
    case_dir.mkdir(parents=True, exist_ok=True)
    reference = build_reference()
    write_projects(case_dir / "projects.csv")
    (case_dir / "reference.fa").write_text(
        f">toy_ref\n{reference}\n", encoding="ascii"
    )
    candidate = amplicon(reference)
    candidate_rc = reverse_complement(candidate)
    empty = candidate
    distractor = mutate(
        amplicon(reference),
        [45, 120],
        ["A", "C"],
    )
    background = [
        mutate(amplicon(reference), [55, 90], ["G", "T"]),
        mutate(amplicon(reference), [75, 130], ["C", "A"]),
        mutate(amplicon(reference), [100, 145], ["T", "G"]),
    ]
    rows = []
    samples_per_project = 20
    for project_index in range(1, 4):
        project_id = f"P{project_index}"
        for sample_index in range(1, samples_per_project + 1):
            sample_id = f"S{sample_index:02d}"
            rows.append(
                {
                    "project_id": project_id,
                    "sample_id": sample_id,
                    "sequence": empty,
                    "reads": 0,
                }
            )
        if positive or project_index <= 2:
            for sample_id in ("S01", "S02"):
                rows.append(
                    {
                        "project_id": project_id,
                        "sample_id": sample_id,
                        "sequence": candidate_rc
                        if project_index == 3
                        else candidate,
                        "reads": 200 + project_index * 10,
                    }
                )
        elif project_index == 3:
            rows.append(
                {
                    "project_id": project_id,
                    "sample_id": "S01",
                    "sequence": candidate_rc,
                    "reads": 180,
                }
            )
        rows.append(
            {
                "project_id": project_id,
                "sample_id": "S03",
                "sequence": distractor,
                "reads": 50,
            }
        )
        rows.append(
            {
                "project_id": project_id,
                "sample_id": f"S{4 + project_index:02d}",
                "sequence": background[project_index - 1],
                "reads": 25,
            }
        )
    with (case_dir / "asv_table.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["project_id", "sample_id", "sequence", "reads"],
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    make_case("basic", positive=True)
    make_case("negative", positive=False)
    print("WROTE benchmark examples")


if __name__ == "__main__":
    main()
