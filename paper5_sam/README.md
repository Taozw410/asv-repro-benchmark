# Paper 5 SAM reproducibility materials

This directory preserves the version-0.2.0 source materials for the Systematic and Applied Microbiology methodology manuscript on common-window standardization, biological-support thresholds and low-abundance 16S rRNA recurrence.

## Contents

- `analysis_scripts/`: project manifests, primer verification, project-specific DADA2 processing, taxonomy, candidate scanning, evidence consolidation, sensitivity analysis and figure/table generation.
- `derived_data/`: candidate-by-project evidence, exact-positive BioSample counts, read-threshold trajectories and project quality control.
- `manuscript_source/`: canonical Markdown source for the manuscript, title page, cover letter, highlights, declarations and figure captions.
- `figures/`: manuscript figures used by the submission builder.
- `submission_build/`: portable DOCX builder and hygiene auditor. Generated files are written below `built_submission/` and `qa/`, which are excluded from version control.

## Rebuild the submission documents

Python 3.10 or later, `python-docx` and Pillow are required.

```bash
python paper5_sam/submission_build/build_sam_submission.py
python paper5_sam/submission_build/audit_sam_submission.py
```

The builder writes the editable manuscript, title page, cover letter, highlights, declarations and supplementary information. The auditor checks word and character limits, citations, reference DOIs, placeholders, internal paths, tracked changes and required manuscript line/page fields.

## Analysis context

The reusable command-line benchmark in `src/asv_repro_benchmark/` implements primer/orientation/window adjudication, exact and standardized presence matrices, Null A/B permutations and BH/BY correction. The `analysis_scripts/` directory preserves the complete project-specific DADA2 and evidence-chain workflow used for this manuscript. These scripts are archival research code and may contain project-local path assumptions; use the reusable CLI for new datasets.

## Data boundary

Raw FASTQ files are not redistributed. Public accessions are listed in the manuscript. Repeated marker-sequence detection does not establish strain identity, persistence, habitat preference, function or a quantitative core.
