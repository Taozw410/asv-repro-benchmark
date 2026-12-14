#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop(
    "usage: Rscript pilot_sel_validation_trunclen.R ",
    "<project_dir> <run_ids_csv> <trunc_f> <trunc_r> <out_dir>"
  )
}

project_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
run_ids <- strsplit(args[2], ",", fixed = TRUE)[[1]]
truncation <- c(as.integer(args[3]), as.integer(args[4]))
out_dir <- args[5]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

error_f_path <- if (length(args) >= 6) {
  args[6]
} else {
  "D:/CodexWork/mic-re/sel_external/PRJNA1542220/error_ref/errF_independent_lean.rds"
}
error_r_path <- if (length(args) >= 7) {
  args[7]
} else {
  "D:/CodexWork/mic-re/sel_external/PRJNA1542220/error_ref/errR.rds"
}
trimmed_f <- file.path(project_dir, "trimmed", paste0(run_ids, "_1.fastq.gz"))
trimmed_r <- file.path(project_dir, "trimmed", paste0(run_ids, "_2.fastq.gz"))
filtered_f <- file.path(out_dir, paste0(run_ids, "_F_filt.fastq.gz"))
filtered_r <- file.path(out_dir, paste0(run_ids, "_R_filt.fastq.gz"))

filtered <- filterAndTrim(
  trimmed_f,
  filtered_f,
  trimmed_r,
  filtered_r,
  truncLen = truncation,
  truncQ = 2,
  maxN = 0,
  maxEE = c(2, 5),
  rm.phix = TRUE,
  minLen = 100,
  compress = TRUE,
  multithread = FALSE,
  verbose = FALSE
)
err_f <- readRDS(error_f_path)
err_r <- readRDS(error_r_path)

rows <- vector("list", length(run_ids))
for (index in seq_along(run_ids)) {
  forward <- dada(
    filtered_f[index],
    err = err_f,
    pool = FALSE,
    multithread = FALSE,
    verbose = FALSE
  )
  reverse <- dada(
    filtered_r[index],
    err = err_r,
    pool = FALSE,
    multithread = FALSE,
    verbose = FALSE
  )
  merged <- mergePairs(
    forward,
    filtered_f[index],
    reverse,
    filtered_r[index],
    minOverlap = 12,
    maxMismatch = 2,
    verbose = FALSE
  )
  merged_reads <- sum(merged$abundance)
  merged_lengths <- nchar(merged$sequence)
  rows[[index]] <- data.frame(
    run_accession = run_ids[index],
    reads_in = filtered[index, "reads.in"],
    filtered = filtered[index, "reads.out"],
    merged = merged_reads,
    merge_fraction = merged_reads / filtered[index, "reads.out"],
    asv_length_mode = if (length(merged_lengths) > 0L) {
      as.integer(names(sort(table(merged_lengths), decreasing = TRUE))[1])
    } else {
      NA_integer_
    },
    stringsAsFactors = FALSE
  )
}
result <- do.call(rbind, rows)
write.csv(result, file.path(out_dir, "pilot_result.csv"), row.names = FALSE)
print(result)
