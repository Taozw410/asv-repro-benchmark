# ASV Reproducibility Benchmark CLI

Version: 0.2.0

Repository: https://github.com/Taozw410/asv-repro-benchmark

Previous CLI release: https://github.com/Taozw410/asv-repro-benchmark/releases/tag/v0.1.0

This package turns the Paper 5 adjudication logic into a small, reusable
command-line benchmark. It is intentionally scoped as a reproducible research
prototype, not as a mature community software platform.

## What it does

- Reads project metadata, a reference FASTA, and long-form ASV tables.
- Verifies primer orientation where primers are present.
- Maps sequences to a declared reference and common coordinate window.
- Produces exact-identity and standardized-identity sample, project, and
  platform-cluster presence matrices.
- Evaluates design-matched Null A and Null B permutations.
- Applies Benjamini-Hochberg and Benjamini-Yekutieli correction.
- Writes a human-readable report, machine-readable audit JSON, and SHA-256
  manifest using a fixed random seed.

## Input schema

`projects.csv` requires:

| Column | Meaning |
| --- | --- |
| `project_id` | Public or local project identifier |
| `platform_cluster` | Independent trial/platform unit |
| `marker` | Marker gene, for example `16S` |
| `region` | Amplicon region label |
| `reference_id` | FASTA record used for orientation/window mapping |
| `window_start` | 0-based inclusive reference coordinate |
| `window_end` | 0-based exclusive reference coordinate |
| `primer_fwd` | Forward primer in 5' to 3' orientation; may be blank |
| `primer_rev` | Reverse primer in 5' to 3' orientation; may be blank |
| `min_samples_per_supported_project` | Per-project sample support gate |

`asv_table.csv` requires `project_id`, `sample_id`, `sequence`, and `reads`.
Sequences may be forward or reverse-complemented. Full primer pairs, one primer,
or no primer may be present.

`reference.fa` contains DNA records named by `reference_id`.

## Run

```bash
PYTHONPATH=src python -m asv_repro_benchmark run \
  --input examples/basic \
  --output /tmp/asv-basic \
  --seed 20261104 \
  --null-replicates 199
```

Windows PowerShell:

```powershell
$env:PYTHONPATH='src'
python -m asv_repro_benchmark run `
  --input examples/basic `
  --output ..\output_work\benchmark_cli_basic `
  --seed 20261104 `
  --null-replicates 199
```

After installation, the equivalent entry point is:

```bash
asv-repro run --input examples/basic --output out
```

Install the release wheel directly:

```bash
pip install https://github.com/Taozw410/asv-repro-benchmark/releases/download/v0.1.0/asv_repro_benchmark-0.1.0-py3-none-any.whl
```

## Output

- `adjudication.csv`: primer, orientation, mapping, and window decision per
  project-sequence row.
- `candidate_results.csv`: project, cluster, sample support, null p-values,
  corrected q-values, and final decisions.
- `presence_sample_*.csv`: sparse sample-level non-zero records.
- `presence_project_*.csv`: project-level sample support matrix.
- `presence_platform_*.csv`: platform-cluster support matrix.
- `benchmark_summary.json`: candidate attrition by evidence layer.
- `audit.json`: input hashes, configuration, invariants, and output hashes.
- `report.md`: human-readable run summary.

`exact` identity uses the primer-trimmed, orientation-corrected sequence before
window extraction. `standardized` identity uses the declared common window after
reference mapping. These are different analysis units and must not be treated as
monotone filters.

## Examples

- `examples/basic/`: a positive structural example in which one sequence reaches
  the three-cluster/two-sample gate in both exact and standardized units. Null
  significance is still data-dependent and is not forced by the fixture.
- `examples/negative/`: the same schema with no sequence passing the three-
  project/two-sample gate.

## Boundaries

The CLI does not estimate prevalence, absolute abundance, biological function,
or diagnostic utility. Null p-values are design-conditional Monte Carlo
estimates. A failed download or unmapped sequence must not be written as a
negative observation. Reference taxonomy is outside this package.

The repository license, author metadata, and archival DOI require author
confirmation.

## Version 0.2.0: Paper 5 SAM reproducibility materials

Version 0.2.0 retains the reusable benchmark CLI and adds the complete manuscript-specific materials under `paper5_sam/`:

- complete project-specific DADA2, taxonomy, candidate-scan and evidence-chain analysis scripts;
- derived candidate, sensitivity and quality-control tables;
- canonical manuscript source and figures;
- a portable editable-DOCX builder and submission hygiene auditor.

See `paper5_sam/README.md` for the scope and rebuild commands. This source update does not change the v0.1.0 command-line algorithm.
