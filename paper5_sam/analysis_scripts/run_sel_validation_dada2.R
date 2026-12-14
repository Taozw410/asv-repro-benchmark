#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: Rscript run_sel_validation_dada2.R <projects_csv> <base_dir> [ncore]")
}

projects_requested <- strsplit(args[1], ",", fixed = TRUE)[[1]]
base_dir <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
ncore <- if (length(args) >= 3) as.integer(args[3]) else 3L

project_dir <- function(project) file.path(base_dir, "projects", project)
raw_dir <- function(project) file.path(project_dir(project), "raw")
dada_dir <- function(project) file.path(base_dir, "dada2", project)

configs <- list(
  PRJNA1512464 = list(
    primer_f = "ACTCCTACGGGAGGCAGCAG",
    primer_r = "GGACTACNVGGGTWTCTAAT",
    primer_pair = "V3V4_338F_806R",
    trunc = c(270L, 250L),
    use_shared_error = TRUE,
    max_ee = c(2, 5),
    note = "NextSeq 2000, V3-V4, binned quality; matched shared error matrix"
  ),
  PRJNA1410387 = list(
    primer_f = "ACTCCTACGGGAGGCAGCAG",
    primer_r = "GGACTACNVGGGTWTCTAAT",
    primer_pair = "V3V4_338F_806R",
    trunc = c(225L, 225L),
    use_shared_error = TRUE,
    max_ee = c(2, 5),
    chimera_min_total_count = 5L,
    note = "NovaSeq 6000, V3-V4, 248 bp reads; matched shared error matrix"
  ),
  PRJNA1294414 = list(
    primer_f = "CCTACGGGNGGCWGCAG",
    primer_r = "GACTACHVGGGTATCTAATCC",
    primer_pair = "V3V4_341F_805R",
    trunc = c(270L, 250L),
    use_shared_error = FALSE,
    max_ee = c(2, 5),
    note = "MiSeq, V3-V4 341F/805R, local project error model; 33 runs share one BioSample"
  ),
  PRJNA1499978 = list(
    primer_f = "ACTCCTACGGGAGGCAGCAG",
    primer_r = "GGACTACNVGGGTWTCTAAT",
    primer_pair = "V3V4_338F_806R",
    trunc = c(270L, 250L),
    use_shared_error = FALSE,
    max_ee = c(2, 5),
    note = "MiSeq, V3-V4 338F/806R, local project error model"
  )
)

cutadapt_exe <- "D:/bioenv/envs/riz16s/Scripts/cutadapt.exe"
shared_err_f <- "D:/CodexWork/mic-re/sel_external/PRJNA1542220/error_ref/errF_independent_lean.rds"
shared_err_r <- "D:/CodexWork/mic-re/sel_external/PRJNA1542220/error_ref/errR.rds"
taxonomy_ref <- "D:/CodexWork/mic-re/ref_region/silva_V3V4_338F_806R.fa.gz"

if (!file.exists(cutadapt_exe)) stop("cutadapt not found: ", cutadapt_exe)
if (!file.exists(taxonomy_ref)) stop("taxonomy reference not found: ", taxonomy_ref)

quality_characters <- function(path, nreads = 200L) {
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, n = nreads * 4L, warn = FALSE)
  quality <- lines[seq(4L, length(lines), by = 4L)]
  length(unique(strsplit(paste(quality, collapse = ""), "", fixed = TRUE)[[1]]))
}

run_project <- function(project) {
  cfg <- configs[[project]]
  if (is.null(cfg)) stop("No processing configuration for ", project)
  raw <- raw_dir(project)
  out <- dada_dir(project)
  trimmed_dir <- file.path(out, "trimmed")
  filtered_dir <- file.path(out, "filtered")
  dir.create(trimmed_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(filtered_dir, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(out, "pipeline.log")
  log_connection <- file(log_path, open = "at")
  on.exit(try(close(log_connection), silent = TRUE), add = TRUE)
  say <- function(...) {
    message <- paste0(...)
    cat(message, "\n", file = stdout(), sep = "")
    writeLines(message, log_connection)
    flush(log_connection)
  }

  metadata <- read.csv(
    file.path(project_dir(project), "sample_metadata.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
  samples_requested <- nrow(metadata)
  sample_names <- as.character(metadata$run_accession)
  input_f <- file.path(raw, paste0(sample_names, "_1.fastq.gz"))
  input_r <- file.path(raw, paste0(sample_names, "_2.fastq.gz"))
  if (any(!file.exists(input_f)) || any(!file.exists(input_r))) {
    stop("FASTQ files are incomplete for ", project)
  }
  names(input_f) <- sample_names
  names(input_r) <- sample_names

  say("===== ", project, " =====")
  say("start=", format(Sys.time()), " samples=", length(sample_names),
      " cores=", ncore)
  say("config: truncLen=", paste(cfg$trunc, collapse = ","),
      " maxEE=", paste(cfg$max_ee, collapse = ","))
  say("primers: ", cfg$primer_pair,
      " forward=", cfg$primer_f, " reverse=", cfg$primer_r)
  say("method note: ", cfg$note)

  quality_chars <- quality_characters(input_f[1])
  say("quality characters in first 200 reads: ", quality_chars)

  cluster <- makePSOCKcluster(ncore)
  on.exit(try(stopCluster(cluster), silent = TRUE), add = TRUE)
  clusterEvalQ(cluster, suppressPackageStartupMessages(library(dada2)))

  trimmed_f <- file.path(trimmed_dir, paste0(sample_names, "_1.fastq.gz"))
  trimmed_r <- file.path(trimmed_dir, paste0(sample_names, "_2.fastq.gz"))
  names(trimmed_f) <- sample_names
  names(trimmed_r) <- sample_names
  cutadapt_path <- file.path(out, "cutadapt_report.csv")

  reuse_trimmed <- all(file.exists(trimmed_f)) &&
    all(file.exists(trimmed_r)) &&
    all(file.info(trimmed_f)$size > 100L) &&
    all(file.info(trimmed_r)$size > 100L) &&
    file.exists(cutadapt_path)
  if (reuse_trimmed) {
    cutadapt_report <- read.csv(cutadapt_path, stringsAsFactors = FALSE)
    say("cutadapt: reuse existing trimmed files")
  } else {
    say("cutadapt: trimming ", cfg$primer_pair,
        " primers and any 5' overhang")
    trim_start <- Sys.time()
    cutadapt_results <- parLapply(
      cluster,
      seq_along(sample_names),
      function(index, inputs_f, inputs_r, outputs_f, outputs_r, executable,
               forward_primer, reverse_primer) {
        command_args <- c(
          "-g", forward_primer,
          "-G", reverse_primer,
          "--discard-untrimmed",
          "--pair-filter=both",
          "-j", "1",
          "-o", outputs_f[index],
          "-p", outputs_r[index],
          inputs_f[index],
          inputs_r[index]
        )
        output <- system2(
          executable,
          args = command_args,
          stdout = TRUE,
          stderr = TRUE
        )
        status <- attr(output, "status")
        text <- paste(output, collapse = "\n")
        if (!is.null(status) && status != 0L) {
          return(data.frame(
            run_accession = basename(inputs_f[index]),
            pairs_in = NA_real_,
            pairs_out = NA_real_,
            status = "FAILED",
            log_tail = substr(text, max(1, nchar(text) - 1000), nchar(text)),
            stringsAsFactors = FALSE
          ))
        }
        match_in <- regexpr("Total read pairs processed: +([0-9,]+)", text, perl = TRUE)
        match_out <- regexpr("Pairs written \\(passing filters\\): +([0-9,]+)", text, perl = TRUE)
        number <- function(match) {
          if (match[1] < 0) return(NA_real_)
          as.numeric(gsub(",", "", sub(".*: +([0-9,]+).*", "\\1", regmatches(text, match))))
        }
        data.frame(
          run_accession = sub("_1.fastq.gz$", "", basename(inputs_f[index])),
          pairs_in = number(match_in),
          pairs_out = number(match_out),
          status = "PASS",
          log_tail = substr(text, max(1, nchar(text) - 1000), nchar(text)),
          stringsAsFactors = FALSE
        )
      },
      inputs_f = input_f,
      inputs_r = input_r,
      outputs_f = trimmed_f,
      outputs_r = trimmed_r,
      executable = cutadapt_exe,
      forward_primer = cfg$primer_f,
      reverse_primer = cfg$primer_r
    )
    cutadapt_report <- do.call(rbind, cutadapt_results)
    write.csv(cutadapt_report, cutadapt_path, row.names = FALSE)
    if (any(cutadapt_report$status != "PASS")) {
      stop("cutadapt failed for samples: ",
           paste(cutadapt_report$run_accession[cutadapt_report$status != "PASS"],
                 collapse = ", "))
    }
    mean_retention <- mean(cutadapt_report$pairs_out / cutadapt_report$pairs_in)
    if (!is.finite(mean_retention) || mean_retention < 0.5) {
      stop("cutadapt mean pair retention is below 50% for ", project)
    }
    say("cutadapt complete: mean pair retention=",
        round(mean_retention * 100, 2), "%",
        " elapsed=", round(difftime(Sys.time(), trim_start, units = "mins"), 1),
        " min")
  }

  filtered_f <- file.path(filtered_dir, paste0(sample_names, "_F_filt.fastq.gz"))
  filtered_r <- file.path(filtered_dir, paste0(sample_names, "_R_filt.fastq.gz"))
  names(filtered_f) <- sample_names
  names(filtered_r) <- sample_names
  filter_path <- file.path(out, "filter_stats.csv")
  filter_params_path <- file.path(out, "filter_params.txt")
  expected_filter_params <- paste(
    paste(cfg$trunc, collapse = ","),
    paste(cfg$max_ee, collapse = ","),
    "truncQ=2;maxN=0;minLen=100;rm.phix=TRUE",
    sep = "|"
  )

  existing_filter_retention <- NA_real_
  if (file.exists(filter_path)) {
    existing_filter <- tryCatch(
      read.csv(filter_path, stringsAsFactors = FALSE),
      error = function(error) NULL
    )
    if (!is.null(existing_filter) &&
        all(c("reads_in", "reads_out") %in% names(existing_filter))) {
      existing_filter_retention <- sum(existing_filter$reads_out) /
        sum(existing_filter$reads_in)
    }
  }
  reuse_filtered <- all(file.exists(filtered_f)) &&
    all(file.exists(filtered_r)) &&
    all(file.info(filtered_f)$size > 100L) &&
    all(file.info(filtered_r)$size > 100L) &&
    file.exists(filter_path) &&
    file.exists(filter_params_path) &&
    identical(
      readLines(filter_params_path, warn = FALSE),
      expected_filter_params
    ) &&
    is.finite(existing_filter_retention) &&
    existing_filter_retention >= 0.2
  if (reuse_filtered) {
    filter_stats <- read.csv(filter_path, stringsAsFactors = FALSE)
    say("filterAndTrim: reuse existing filtered files")
  } else {
    say("filterAndTrim: truncLen=", paste(cfg$trunc, collapse = ","))
    filter_start <- Sys.time()
    filter_results <- parLapply(
      cluster,
      seq_along(sample_names),
      function(index, inputs_f, inputs_r, outputs_f, outputs_r, truncation, expected_errors) {
        result <- dada2::filterAndTrim(
          inputs_f[index],
          outputs_f[index],
          inputs_r[index],
          outputs_r[index],
          truncLen = truncation,
          truncQ = 2,
          maxN = 0,
          maxEE = expected_errors,
          rm.phix = TRUE,
          minLen = 100,
          compress = TRUE,
          multithread = FALSE,
          verbose = FALSE
        )
        data.frame(
          run_accession = sub("_1.fastq.gz$", "", basename(inputs_f[index])),
          reads_in = as.integer(result[1, "reads.in"]),
          reads_out = as.integer(result[1, "reads.out"]),
          stringsAsFactors = FALSE
        )
      },
      inputs_f = trimmed_f,
      inputs_r = trimmed_r,
      outputs_f = filtered_f,
      outputs_r = filtered_r,
      truncation = cfg$trunc,
      expected_errors = cfg$max_ee
    )
    filter_stats <- do.call(rbind, filter_results)
    write.csv(filter_stats, filter_path, row.names = FALSE)
    writeLines(expected_filter_params, filter_params_path)
    say("filter complete: retained=",
        sum(filter_stats$reads_out), "/", sum(filter_stats$reads_in),
        " (", round(100 * sum(filter_stats$reads_out) /
                      sum(filter_stats$reads_in), 2), "%) elapsed=",
        round(difftime(Sys.time(), filter_start, units = "mins"), 1), " min")
  }

  keep <- filter_stats$reads_out > 0L
  if (!any(keep)) stop("No samples retained after filtering for ", project)
  filtered_f <- filtered_f[keep]
  filtered_r <- filtered_r[keep]
  sample_names <- sample_names[keep]
  metadata <- metadata[match(sample_names, metadata$run_accession), , drop = FALSE]
  filter_stats <- filter_stats[match(sample_names, filter_stats$run_accession), , drop = FALSE]
  say("samples retained after filter: ", length(sample_names), "/", length(keep))

  err_f_path <- file.path(out, "errF.rds")
  err_r_path <- file.path(out, "errR.rds")
  if (cfg$use_shared_error) {
    if (!file.exists(shared_err_f) || !file.exists(shared_err_r)) {
      stop("Shared error matrices are missing")
    }
    err_f <- readRDS(shared_err_f)
    err_r <- readRDS(shared_err_r)
    saveRDS(err_f, err_f_path)
    saveRDS(err_r, err_r_path)
    say("errors: using matched V3-V4 shared matrices")
  } else if (file.exists(err_f_path) && file.exists(err_r_path)) {
    err_f <- readRDS(err_f_path)
    err_r <- readRDS(err_r_path)
    say("errors: reuse cached project error matrices")
  } else {
    learn_n <- min(6L, length(filtered_f))
    say("errors: learning project-specific matrices from ", learn_n, " samples")
    learn_start <- Sys.time()
    err_f <- learnErrors(
      filtered_f[seq_len(learn_n)],
      nbases = 1e7,
      multithread = FALSE,
      verbose = FALSE,
      MAX_CONSIST = 8
    )
    err_r <- learnErrors(
      filtered_r[seq_len(learn_n)],
      nbases = 1e7,
      multithread = FALSE,
      verbose = FALSE,
      MAX_CONSIST = 8
    )
    saveRDS(err_f, err_f_path)
    saveRDS(err_r, err_r_path)
    say("errors learned in ",
        round(difftime(Sys.time(), learn_start, units = "mins"), 1), " min")
  }

  mergers_path <- file.path(out, "mergers.rds")
  reuse_mergers <- file.exists(mergers_path) &&
    file.info(mergers_path)$mtime > max(file.info(filtered_f)$mtime)
  if (reuse_mergers) {
    mergers <- readRDS(mergers_path)
    names(mergers) <- sample_names
    say("denoise+merge: reuse cached mergers")
  } else {
    say("denoise+merge: dada(pool=FALSE) + mergePairs")
    denoise_start <- Sys.time()
    mergers <- parLapply(
      cluster,
      seq_along(filtered_f),
      function(index, forward_paths, reverse_paths, error_forward, error_reverse) {
        forward <- dada2::dada(
          forward_paths[index],
          err = error_forward,
          pool = FALSE,
          multithread = FALSE,
          verbose = FALSE
        )
        reverse <- dada2::dada(
          reverse_paths[index],
          err = error_reverse,
          pool = FALSE,
          multithread = FALSE,
          verbose = FALSE
        )
        dada2::mergePairs(
          forward,
          forward_paths[index],
          reverse,
          reverse_paths[index],
          minOverlap = 12,
          maxMismatch = 2,
          verbose = FALSE
        )
      },
      forward_paths = filtered_f,
      reverse_paths = filtered_r,
      error_forward = err_f,
      error_reverse = err_r
    )
    names(mergers) <- sample_names
    saveRDS(mergers, mergers_path)
    say("denoise+merge complete in ",
        round(difftime(Sys.time(), denoise_start, units = "mins"), 1), " min")
  }

  seqtab_prechimera_path <- file.path(out, "seqtab_prechimera.rds")
  reuse_prechimera <- file.exists(seqtab_prechimera_path) &&
    file.info(seqtab_prechimera_path)$mtime > file.info(mergers_path)$mtime
  if (reuse_prechimera) {
    seqtab <- readRDS(seqtab_prechimera_path)
    seqtab <- seqtab[match(sample_names, rownames(seqtab)), , drop = FALSE]
    say("pre-chimera table: reuse existing table")
  } else {
    seqtab <- makeSequenceTable(mergers)
    seqtab <- seqtab[match(sample_names, rownames(seqtab)), , drop = FALSE]
    saveRDS(seqtab, seqtab_prechimera_path)
    write.csv(seqtab, file.path(out, "asv_table_prechimera.csv"))
  }
  say("pre-chimera table: ", nrow(seqtab), " samples x ", ncol(seqtab), " ASVs")
  seqtab_full <- seqtab
  chimera_min_total_count <- if (
    is.null(cfg$chimera_min_total_count)
  ) 1L else as.integer(cfg$chimera_min_total_count)
  if (chimera_min_total_count > 1L) {
    keep_asvs <- colSums(seqtab_full) >= chimera_min_total_count
    seqtab <- seqtab_full[, keep_asvs, drop = FALSE]
    write.csv(
      seqtab,
      file.path(out, "asv_table_prechimera_analysis.csv")
    )
    say(
      "pre-chimera abundance filter: min_total_count=",
      chimera_min_total_count,
      " ASVs=", sum(keep_asvs), "/", ncol(seqtab_full),
      " reads_retained=", round(sum(seqtab) / sum(seqtab_full), 4)
    )
  }

  seqtab_nochim_path <- file.path(out, "seqtab_nochim.rds")
  reuse_nochimera <- file.exists(seqtab_nochim_path) &&
    file.info(seqtab_nochim_path)$mtime >
      file.info(seqtab_prechimera_path)$mtime
  if (file.exists(seqtab_nochim_path)) {
    existing_nochimera <- tryCatch(
      readRDS(seqtab_nochim_path),
      error = function(error) NULL
    )
    reuse_nochimera <- !is.null(existing_nochimera) &&
      identical(rownames(existing_nochimera), rownames(seqtab)) &&
      all(colnames(existing_nochimera) %in% colnames(seqtab))
  }
  if (reuse_nochimera) {
    seqtab_nochim <- readRDS(seqtab_nochim_path)
    say("chimera: reuse existing sample-wise pooled result")
  } else {
    say("chimera: sample-wise pooled removal (parallel across samples)")
    chimera_start <- Sys.time()
    sample_inputs <- lapply(seq_len(nrow(seqtab)), function(index) {
      values <- seqtab[index, , drop = TRUE]
      kept <- values > 0
      list(
        run_accession = rownames(seqtab)[index],
        sequences = colnames(seqtab)[kept],
        counts = as.integer(values[kept])
      )
    })
    chimeric_results <- parLapply(
      cluster,
      sample_inputs,
      function(item) {
        sample_table <- matrix(
          item$counts,
          nrow = 1L,
          dimnames = list(item$run_accession, item$sequences)
        )
        output_table <- dada2::removeBimeraDenovo(
          sample_table,
          method = "pooled",
          multithread = FALSE,
          verbose = FALSE
        )
        values <- output_table[1L, , drop = TRUE]
        kept <- values > 0L
        list(
          run_accession = item$run_accession,
          sequences = colnames(output_table)[kept],
          counts = as.integer(values[kept])
        )
      }
    )
    all_sequences <- unique(unlist(
      lapply(chimeric_results, function(item) item$sequences),
      use.names = FALSE
    ))
    if (length(all_sequences) == 0L) {
      stop("All ASVs were removed as chimeras for ", project)
    }
    seqtab_nochim <- matrix(
      0L,
      nrow = nrow(seqtab),
      ncol = length(all_sequences),
      dimnames = list(rownames(seqtab), all_sequences)
    )
    for (index in seq_along(chimeric_results)) {
      item <- chimeric_results[[index]]
      if (length(item$sequences) == 0L) next
      seqtab_nochim[index, item$sequences] <- item$counts
    }
    say("chimera complete in ",
        round(difftime(Sys.time(), chimera_start, units = "mins"), 1), " min")
  }
  saveRDS(seqtab_nochim, file.path(out, "seqtab_nochim.rds"))
  write.csv(seqtab_nochim, file.path(out, "asv_table.csv"))
  say("post-chimera table: ", nrow(seqtab_nochim), " samples x ",
      ncol(seqtab_nochim), " ASVs; reads retained=",
      round(sum(seqtab_nochim) / sum(seqtab), 4))

  tracking <- data.frame(
    run_accession = sample_names,
    reads_in = filter_stats$reads_in,
    filtered = filter_stats$reads_out,
    merged = vapply(mergers, function(item) sum(item$abundance), numeric(1)),
    prechimera = rowSums(seqtab_full),
    nonchim = rowSums(seqtab_nochim),
    stringsAsFactors = FALSE
  )
  tracking$merge_fraction <- tracking$merged / tracking$filtered
  tracking$input_retention <- tracking$nonchim / tracking$reads_in
  tracking <- merge(
    metadata,
    tracking,
    by = "run_accession",
    all.y = TRUE,
    sort = FALSE
  )
  tracking <- tracking[match(sample_names, tracking$run_accession), , drop = FALSE]
  write.csv(tracking, file.path(out, "read_tracking.csv"), row.names = FALSE)

  if (identical(Sys.getenv("SEL_DEFER_TAXONOMY"), "1")) {
    asv_lengths_deferred <- nchar(colnames(seqtab_nochim))
    length_mode_deferred <- as.integer(
      names(sort(table(asv_lengths_deferred), decreasing = TRUE))[1]
    )
    stage_qc <- data.frame(
      project = project,
      samples_requested = samples_requested,
      samples_filtered = nrow(seqtab_nochim),
      input_reads = sum(tracking$reads_in),
      filtered_reads = sum(tracking$filtered),
      merged_reads = sum(tracking$merged),
      nonchim_reads = sum(tracking$nonchim),
      filter_retention = sum(tracking$filtered) / sum(tracking$reads_in),
      median_filtered_to_merged = median(tracking$merge_fraction),
      final_input_retention = sum(tracking$nonchim) / sum(tracking$reads_in),
      prechimera_asvs = ncol(seqtab_full),
      chimera_input_asvs = ncol(seqtab),
      chimera_min_total_count = chimera_min_total_count,
      prefilter_read_retention = sum(seqtab) / sum(seqtab_full),
      nonchimera_asvs = ncol(seqtab_nochim),
      chimera_read_retention = sum(seqtab_nochim) / sum(seqtab),
      chimera_method = "pooled_by_sample",
      asv_length_mode = length_mode_deferred,
      asv_length_mode_fraction = mean(asv_lengths_deferred == length_mode_deferred),
      quality_characters_first_file = quality_chars,
      shared_error_matrix = cfg$use_shared_error,
      trunc_len_f = cfg$trunc[1],
      trunc_len_r = cfg$trunc[2],
      max_ee = paste(cfg$max_ee, collapse = ","),
      primer_pair = cfg$primer_pair,
      stringsAsFactors = FALSE
    )
    write.csv(stage_qc, file.path(out, "project_qc_stage.csv"), row.names = FALSE)
    writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
    say("DADA2 tables complete; taxonomy deferred to shared union assignment")
    return(invisible(NULL))
  }

  taxonomy_path <- file.path(out, "asv_taxonomy.csv")
  reuse_taxonomy <- file.exists(taxonomy_path) &&
    file.exists(file.path(out, "seqtab_nochim.rds")) &&
    file.info(taxonomy_path)$mtime > file.info(file.path(out, "seqtab_nochim.rds"))$mtime
  if (reuse_taxonomy) {
    taxonomy <- as.matrix(read.csv(
      taxonomy_path,
      row.names = 1,
      check.names = FALSE,
      stringsAsFactors = FALSE
    ))
    taxonomy <- taxonomy[colnames(seqtab_nochim), , drop = FALSE]
    say("taxonomy: reuse existing assignment")
  } else {
    say("taxonomy: memory-bounded chunked assignTaxonomy")
    taxonomy_start <- Sys.time()
    try(stopCluster(cluster), silent = TRUE)
    cluster <- makePSOCKcluster(1L)
    on.exit(try(stopCluster(cluster), silent = TRUE), add = TRUE)
    clusterEvalQ(cluster, suppressPackageStartupMessages(library(dada2)))
    taxonomy_threads <- max(1L, min(4L, ncore + 1L))
    say("taxonomy: one worker with ", taxonomy_threads,
        " RcppParallel threads")
    taxonomy_chunk_dir <- file.path(out, "taxonomy_chunks")
    dir.create(taxonomy_chunk_dir, recursive = TRUE, showWarnings = FALSE)
    sequences <- colnames(seqtab_nochim)
    chunk_size <- 20000L
    chunk_starts <- seq.int(1L, length(sequences), by = chunk_size)
    chunk_tasks <- lapply(seq_along(chunk_starts), function(index) {
      start <- chunk_starts[index]
      end <- min(index * chunk_size, length(sequences))
      list(
        index = index,
        sequences = sequences[start:end],
        path = file.path(
          taxonomy_chunk_dir,
          sprintf("part_%05d.csv", index)
        )
      )
    })
    chunk_status <- parLapply(
      cluster,
      chunk_tasks,
      function(task, reference_path, taxonomy_threads) {
        if (file.exists(task$path) && file.info(task$path)$size > 100L) {
          existing <- tryCatch(
            read.csv(
              task$path,
              row.names = 1,
              check.names = FALSE,
              stringsAsFactors = FALSE
            ),
            error = function(error) NULL
          )
          if (!is.null(existing) &&
              identical(rownames(existing), task$sequences)) {
            return(data.frame(
              index = task$index,
              sequences = length(task$sequences),
              reused = TRUE,
              stringsAsFactors = FALSE
            ))
          }
        }
        taxonomy <- dada2::assignTaxonomy(
          task$sequences,
          reference_path,
          multithread = taxonomy_threads,
          verbose = FALSE
        )
        taxonomy <- taxonomy[task$sequences, , drop = FALSE]
        write.csv(taxonomy, task$path)
        data.frame(
          index = task$index,
          sequences = length(task$sequences),
          reused = FALSE,
          stringsAsFactors = FALSE
        )
      },
      reference_path = taxonomy_ref,
      taxonomy_threads = taxonomy_threads
    )
    chunk_status <- do.call(rbind, chunk_status)
    write.csv(
      chunk_status,
      file.path(taxonomy_chunk_dir, "chunk_manifest.csv"),
      row.names = FALSE
    )
    chunk_results <- lapply(chunk_tasks, function(task) {
      as.matrix(read.csv(
        task$path,
        row.names = 1,
        check.names = FALSE,
        stringsAsFactors = FALSE
      ))
    })
    taxonomy <- do.call(rbind, chunk_results)
    taxonomy <- taxonomy[colnames(seqtab_nochim), , drop = FALSE]
    write.csv(taxonomy, taxonomy_path)
    say("taxonomy complete in ",
        round(difftime(Sys.time(), taxonomy_start, units = "mins"), 1), " min")
  }

  asv_lengths <- nchar(colnames(seqtab_nochim))
  length_mode <- as.integer(names(sort(table(asv_lengths), decreasing = TRUE))[1])
  annotated <- function(rank) {
    if (!rank %in% colnames(taxonomy)) return(NA_real_)
    values <- trimws(taxonomy[, rank])
    mean(!is.na(values) & nzchar(values) & toupper(values) != "NA")
  }
  annotated_mask <- function(rank) {
    if (!rank %in% colnames(taxonomy)) {
      return(rep(FALSE, ncol(seqtab_nochim)))
    }
    values <- trimws(taxonomy[, rank])
    !is.na(values) & nzchar(values) & toupper(values) != "NA"
  }
  genus_mask <- annotated_mask("Genus")
  genus_annotated_read_fraction <- if (any(genus_mask)) {
    sum(seqtab_nochim[, genus_mask, drop = FALSE]) / sum(seqtab_nochim)
  } else {
    0
  }
  median_merge_fraction <- median(tracking$merge_fraction)
  final_input_retention <- sum(tracking$nonchim) / sum(tracking$reads_in)
  if (!is.finite(median_merge_fraction) || median_merge_fraction < 0.4) {
    stop("Median merged/filtered fraction is below 40% for ", project)
  }
  if (!is.finite(final_input_retention) || final_input_retention < 0.3) {
    stop("Final input retention is below 30% for ", project)
  }
  qc <- data.frame(
    project = project,
    samples_requested = length(read.csv(
      file.path(project_dir(project), "sample_metadata.csv"),
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM"
    )$run_accession),
    samples_filtered = nrow(seqtab_nochim),
    input_reads = sum(tracking$reads_in),
    filtered_reads = sum(tracking$filtered),
    merged_reads = sum(tracking$merged),
    nonchim_reads = sum(tracking$nonchim),
    filter_retention = sum(tracking$filtered) / sum(tracking$reads_in),
    median_filtered_to_merged = median_merge_fraction,
    final_input_retention = final_input_retention,
    prechimera_asvs = ncol(seqtab),
    nonchimera_asvs = ncol(seqtab_nochim),
    chimera_read_retention = sum(seqtab_nochim) / sum(seqtab),
    chimera_method = "pooled_by_sample",
    asv_length_mode = length_mode,
    asv_length_mode_fraction = mean(asv_lengths == length_mode),
    phylum_annotated_fraction = annotated("Phylum"),
    class_annotated_fraction = annotated("Class"),
    order_annotated_fraction = annotated("Order"),
    family_annotated_fraction = annotated("Family"),
    genus_annotated_fraction = annotated("Genus"),
    genus_annotated_read_fraction = genus_annotated_read_fraction,
    quality_characters_first_file = quality_chars,
    shared_error_matrix = cfg$use_shared_error,
    trunc_len_f = cfg$trunc[1],
    trunc_len_r = cfg$trunc[2],
    max_ee = paste(cfg$max_ee, collapse = ","),
    primer_pair = cfg$primer_pair,
    stringsAsFactors = FALSE
  )
  write.csv(qc, file.path(out, "project_qc.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
  say("DONE ", project, " at ", format(Sys.time()))
}

for (project in projects_requested) {
  run_project(project)
}


