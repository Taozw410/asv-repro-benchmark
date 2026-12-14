#!/usr/bin/env python3
"""Probe local paired FASTQ files for common 16S primer combinations."""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

FORWARD_PRIMERS = {
    "338F": "ACTCCTACGGGAGGCAGCAG",
    "341F": "CCTACGGGNGGCWGCAG",
    "515F": "GTGYCAGCMGCCGCGGTAA",
    "515Fb": "GTGCCAGCMGCCGCGGTAA",
}

REVERSE_PRIMERS = {
    "806R": "GGACTACNVGGGTWTCTAAT",
    "806Rb": "GGACTACHVGGGTWTCTAAT",
    "805R": "GACTACHVGGGTATCTAATCC",
}

PAIRS = [
    ("338F", "806R"),
    ("338F", "806Rb"),
    ("341F", "805R"),
    ("341F", "806R"),
    ("515F", "806R"),
    ("515Fb", "806Rb"),
]


def read_fastq_sequences(path: Path, limit: int) -> list[str]:
    sequences: list[str] = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii", errors="replace") as handle:
        while len(sequences) < limit:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            if sequence:
                sequences.append(sequence)
    return sequences


def iupac_prefix_matches(sequence: str, pattern: str) -> bool:
    if len(sequence) < len(pattern):
        return False
    return all(
        observed in IUPAC.get(expected, "")
        for observed, expected in zip(sequence, pattern)
    )


def contains_within_prefix(
    sequence: str,
    pattern: str,
    search_prefix: int,
) -> tuple[bool, int]:
    width = len(pattern)
    maximum = min(len(sequence), search_prefix)
    for start in range(max(0, maximum - width + 1)):
        if iupac_prefix_matches(sequence[start : start + width], pattern):
            return True, start
    return False, -1


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("project")
    parser.add_argument("r1")
    parser.add_argument("r2")
    parser.add_argument("output")
    parser.add_argument("--reads", type=int, default=1000)
    parser.add_argument("--search-prefix", type=int, default=60)
    args = parser.parse_args()

    r1_sequences = read_fastq_sequences(Path(args.r1), args.reads)
    r2_sequences = read_fastq_sequences(Path(args.r2), args.reads)
    sequence_count = min(len(r1_sequences), len(r2_sequences))
    r1_sequences = r1_sequences[:sequence_count]
    r2_sequences = r2_sequences[:sequence_count]

    rows: list[dict[str, object]] = []
    for forward_name, reverse_name in PAIRS:
        forward = FORWARD_PRIMERS[forward_name]
        reverse = REVERSE_PRIMERS[reverse_name]
        forward_prefix = sum(
            iupac_prefix_matches(sequence, forward) for sequence in r1_sequences
        )
        reverse_prefix = sum(
            iupac_prefix_matches(sequence, reverse) for sequence in r2_sequences
        )
        paired_prefix = 0
        forward_near_start = 0
        reverse_near_start = 0
        paired_near_start = 0
        offsets: list[int] = []
        for forward_sequence, reverse_sequence in zip(r1_sequences, r2_sequences):
            forward_hit, forward_offset = contains_within_prefix(
                forward_sequence, forward, args.search_prefix
            )
            reverse_hit, _ = contains_within_prefix(
                reverse_sequence, reverse, args.search_prefix
            )
            paired = iupac_prefix_matches(forward_sequence, forward) and iupac_prefix_matches(
                reverse_sequence, reverse
            )
            paired_prefix += int(paired)
            forward_near_start += int(forward_hit)
            reverse_near_start += int(reverse_hit)
            paired_near_start += int(forward_hit and reverse_hit)
            if forward_hit:
                offsets.append(forward_offset)
        rows.append(
            {
                "project": args.project,
                "primer_pair": f"{forward_name}_{reverse_name}",
                "reads_examined": sequence_count,
                "forward_prefix_hits": forward_prefix,
                "reverse_prefix_hits": reverse_prefix,
                "paired_prefix_hits": paired_prefix,
                "paired_prefix_fraction": (
                    paired_prefix / sequence_count if sequence_count else 0.0
                ),
                "forward_near_start_hits": forward_near_start,
                "reverse_near_start_hits": reverse_near_start,
                "paired_near_start_hits": paired_near_start,
                "paired_near_start_fraction": (
                    paired_near_start / sequence_count if sequence_count else 0.0
                ),
                "forward_offset_median": (
                    sorted(offsets)[len(offsets) // 2] if offsets else ""
                ),
            }
        )

    rows.sort(
        key=lambda row: (
            int(row["paired_near_start_hits"]),
            int(row["paired_prefix_hits"]),
        ),
        reverse=True,
    )
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0]) if rows else []
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
