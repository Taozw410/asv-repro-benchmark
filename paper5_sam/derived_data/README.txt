SAM derived-data archive
=======================

This archive contains the derived summary tables used to generate the main
manuscript tables and evidence statements.

Files
-----
Table_S1_candidate_project_evidence.csv
  Candidate-by-project evidence. Positive and eligible counts refer to
  BioSamples. The strict-rhizosphere column records inclusion or exclusion.

Table_S2_read_threshold_sensitivity.csv
  Number of projects with at least two positive BioSamples at minimum exact
  read thresholds of 1, 2, 3, 5 and 10.

consolidated_candidate_support.csv
  Consolidated strict rhizosphere support after excluding technical-only and
  non-rhizosphere evidence.

exact_positive_samples.csv
  Run- and BioSample-level exact matches, matching scope, exact reads,
  non-chimeric read denominator and exact relative abundance.

four_project_quality_control.csv
  Project-level DADA2 and taxonomy quality-control metrics for the four
  completely reprocessed projects.

Notes
-----
Raw reads are available from NCBI SRA/ENA under the BioProject accessions in
the manuscript. Analysis and manuscript-reproduction code is available at:
https://github.com/Taozw410/asv-repro-benchmark
