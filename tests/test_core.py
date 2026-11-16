from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from asv_repro_benchmark.cli import run_benchmark
from asv_repro_benchmark.core import (
    best_ungapped_mapping,
    read_fasta,
    reverse_complement,
    sha256_file,
    standardize_sequence,
    trim_and_orient,
)


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


class SequenceTests(unittest.TestCase):
    def test_primer_orientation_round_trip(self) -> None:
        primer_fwd = "AGAGTTTGATCCTGGCTCAG"
        primer_rev = "GGACTACAGGGGTATCTAAT"
        payload = "ACGT" * 25
        forward = (
            primer_fwd
            + payload
            + reverse_complement(primer_rev)
        )
        reverse = reverse_complement(forward)
        forward_payload, forward_orientation, forward_evidence = trim_and_orient(
            forward, primer_fwd, primer_rev
        )
        reverse_payload, reverse_orientation, reverse_evidence = trim_and_orient(
            reverse, primer_fwd, primer_rev
        )
        self.assertEqual(forward_payload, payload)
        self.assertEqual(reverse_payload, payload)
        self.assertEqual(forward_orientation, "forward")
        self.assertEqual(reverse_orientation, "reverse_complement")
        self.assertEqual(forward_evidence, "FULL_PAIR_FORWARD")
        self.assertEqual(reverse_evidence, "FULL_PAIR_REVERSE")

    def test_common_window_extraction(self) -> None:
        reference = "ACGT" * 50
        payload = reference[20:180]
        standardized, metadata = standardize_sequence(
            payload,
            reference,
            window_start=60,
            window_end=140,
            primer_orientation="forward",
        )
        self.assertEqual(standardized, reference[60:140])
        self.assertTrue(metadata["covers_window"])
        self.assertEqual(metadata["standardization_status"], "STANDARDIZED")

    def test_ungapped_mapping_recovers_offset(self) -> None:
        reference = read_fasta(EXAMPLES / "basic" / "reference.fa")["toy_ref"]
        query = reference[53:153]
        start, end, mismatches, identity = best_ungapped_mapping(query, reference)
        self.assertEqual((start, end), (53, 153))
        self.assertEqual(mismatches, 0)
        self.assertEqual(identity, 1.0)


class EndToEndTests(unittest.TestCase):
    def test_positive_and_negative_examples(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            positive = run_benchmark(
                EXAMPLES / "basic",
                root / "positive",
                seed=20261104,
                null_replicates=99,
                min_mapping_identity=0.80,
                overwrite=False,
            )
            negative = run_benchmark(
                EXAMPLES / "negative",
                root / "negative",
                seed=20261104,
                null_replicates=99,
                min_mapping_identity=0.80,
                overwrite=False,
            )
            self.assertEqual(positive["status"], "PASS")
            self.assertEqual(negative["status"], "PASS")
            self.assertEqual(
                positive["summary"]["exact"]["sample_supported_k3"], 1
            )
            self.assertEqual(
                positive["summary"]["standardized"]["sample_supported_k3"], 1
            )
            self.assertEqual(
                negative["summary"]["exact"]["sample_supported_k3"], 0
            )
            self.assertEqual(
                negative["summary"]["standardized"]["sample_supported_k3"], 0
            )

    def test_fixed_seed_is_deterministic(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output_a = root / "a"
            output_b = root / "b"
            for output in (output_a, output_b):
                result = run_benchmark(
                    EXAMPLES / "basic",
                    output,
                    seed=20261104,
                    null_replicates=49,
                    min_mapping_identity=0.80,
                    overwrite=False,
                )
                self.assertEqual(result["status"], "PASS")
            self.assertEqual(
                sha256_file(output_a / "candidate_results.csv"),
                sha256_file(output_b / "candidate_results.csv"),
            )
            self.assertEqual(
                sha256_file(output_a / "benchmark_summary.json"),
                sha256_file(output_b / "benchmark_summary.json"),
            )


if __name__ == "__main__":
    unittest.main()
