#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(
    "usage: Rscript taxonomy_sel_validation_union.R ",
    "<base_dir> <projects_csv> <reference_fasta> <threads> [chunk_size]"
  )
}

base_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
projects <- strsplit(args[2], ",", fixed = TRUE)[[1]]
reference_fasta <- args[3]
threads <- as.integer(args[4])
chunk_size <- if (length(args) >= 5) as.integer(args[5]) else 20000L
max_asvs <- if (length(args) >= 6) as.integer(args[6]) else .Machine$integer.max
extra_fasta <- if (length(args) >= 7) args[7] else ""

dada_root <- file.path(base_dir, "dada2")
taxonomy_dir <- file.path(base_dir, "shared_taxonomy")
chunk_dir <- file.path(taxonomy_dir, "chunks")
dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(taxonomy_dir, "taxonomy_union.log")
log_connection <- file(log_path, open = "at")
on.exit(try(close(log_connection), silent = TRUE), add = TRUE)

say <- function(...) {
  message <- paste0(...)
  cat(message, "\n", sep = "")
  writeLines(message, log_connection)
  flush(log_connection)
}

if (!file.exists(reference_fasta)) {
  stop("Taxonomy reference not found: ", reference_fasta)
}

seqtabs <- list()
for (project in projects) {
  path <- file.path(dada_root, project, "seqtab_nochim.rds")
  if (!file.exists(path)) {
    stop("Missing post-chimera table for ", project, ": ", path)
  }
  seqtabs[[project]] <- readRDS(path)
}
all_sequences <- sort(unique(unlist(
  lapply(seqtabs, colnames),
  use.names = FALSE
)))
abundance <- numeric(length(all_sequences))
names(abundance) <- all_sequences
for (seqtab in seqtabs) {
  totals <- colSums(seqtab)
  abundance[names(totals)] <- abundance[names(totals)] + totals
}
sequences <- names(sort(abundance, decreasing = TRUE))[
  seq_len(min(max_asvs, length(all_sequences)))
]
if (nzchar(extra_fasta)) {
  if (!file.exists(extra_fasta)) {
    stop("Extra FASTA not found: ", extra_fasta)
  }
  extra_lines <- readLines(extra_fasta, warn = FALSE)
  extra_sequences <- character(0)
  current <- character(0)
  for (line in extra_lines) {
    if (startsWith(line, ">")) {
      if (length(current) > 0L) {
        extra_sequences <- c(extra_sequences, paste0(current, collapse = ""))
      }
      current <- character(0)
    } else if (nzchar(line)) {
      current <- c(current, trimws(line))
    }
  }
  if (length(current) > 0L) {
    extra_sequences <- c(extra_sequences, paste0(current, collapse = ""))
  }
  sequences <- unique(c(sequences, toupper(extra_sequences)))
}
master_path <- file.path(taxonomy_dir, "asv_taxonomy_union.csv")
existing_taxonomy <- NULL
if (file.exists(master_path)) {
  existing_taxonomy <- as.matrix(read.csv(
    master_path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  ))
}
missing_sequences <- if (is.null(existing_taxonomy)) {
  sequences
} else {
  setdiff(sequences, rownames(existing_taxonomy))
}
say(
  "start=", format(Sys.time()),
  " projects=", length(projects),
  " project_asvs=", paste(
    vapply(seqtabs, ncol, integer(1)),
    collapse = ","
  ),
  " union_asvs=", length(all_sequences),
  " taxonomy_target_asvs=", length(sequences),
  " target_read_fraction=", round(
    sum(abundance[intersect(sequences, names(abundance))]) / sum(abundance),
    4
  ),
  " existing_taxonomy=", if (is.null(existing_taxonomy)) {
    0
  } else {
    nrow(existing_taxonomy)
  },
  " missing_sequences=", length(missing_sequences),
  " threads=", threads,
  " chunk_size=", chunk_size
)

chunk_starts <- if (length(missing_sequences) == 0L) {
  integer(0)
} else {
  seq.int(1L, length(missing_sequences), by = chunk_size)
}
chunk_taxonomies <- vector("list", length(chunk_starts))
chunk_started <- Sys.time()
for (index in seq_along(chunk_starts)) {
  start <- chunk_starts[index]
  end <- min(index * chunk_size, length(missing_sequences))
  chunk_sequences <- missing_sequences[start:end]
  chunk_path <- file.path(chunk_dir, sprintf("part_%05d.csv", index))
  if (file.exists(chunk_path) && file.info(chunk_path)$size > 100L) {
    existing <- tryCatch(
      read.csv(
        chunk_path,
        row.names = 1,
        check.names = FALSE,
        stringsAsFactors = FALSE
      ),
      error = function(error) NULL
    )
    if (!is.null(existing) &&
        identical(rownames(existing), chunk_sequences)) {
      chunk_taxonomies[[index]] <- as.matrix(existing)
      say("chunk ", index, "/", length(chunk_starts), ": reuse checkpoint")
      next
    }
  }
  chunk_time <- Sys.time()
  taxonomy <- assignTaxonomy(
    chunk_sequences,
    reference_fasta,
    multithread = threads,
    verbose = FALSE
  )
  taxonomy <- taxonomy[chunk_sequences, , drop = FALSE]
  write.csv(taxonomy, chunk_path)
  chunk_taxonomies[[index]] <- taxonomy
  say(
    "chunk ", index, "/", length(chunk_starts),
    ": sequences=", length(chunk_sequences),
    " elapsed_min=", round(
      as.numeric(difftime(Sys.time(), chunk_time, units = "mins")),
      2
    )
  )
}

new_taxonomy <- if (length(chunk_taxonomies) > 0L) {
  do.call(rbind, chunk_taxonomies)
} else {
  NULL
}
taxonomy_union <- if (is.null(existing_taxonomy)) {
  new_taxonomy
} else if (is.null(new_taxonomy)) {
  existing_taxonomy
} else {
  rbind(existing_taxonomy, new_taxonomy)
}
taxonomy_union <- taxonomy_union[!duplicated(rownames(taxonomy_union)), , drop = FALSE]
taxonomy_union <- taxonomy_union[sequences, , drop = FALSE]
write.csv(
  taxonomy_union,
  master_path
)
say(
  "union taxonomy complete in ",
  round(as.numeric(difftime(Sys.time(), chunk_started, units = "mins")), 2),
  " min"
)

annotated_mask <- function(values) {
  values <- trimws(as.character(values))
  !is.na(values) & nzchar(values) & toupper(values) != "NA"
}

qc_rows <- vector("list", length(projects))
for (index in seq_along(projects)) {
  project <- projects[index]
  project_dir <- file.path(dada_root, project)
  seqtab <- seqtabs[[project]]
  project_sequences <- colnames(seqtab)
  project_taxonomy <- matrix(
    NA_character_,
    nrow = length(project_sequences),
    ncol = ncol(taxonomy_union),
    dimnames = list(project_sequences, colnames(taxonomy_union))
  )
  classified <- intersect(project_sequences, rownames(taxonomy_union))
  project_taxonomy[classified, ] <- taxonomy_union[classified, , drop = FALSE]
  write.csv(
    project_taxonomy,
    file.path(project_dir, "asv_taxonomy.csv")
  )

  stage_qc_path <- file.path(project_dir, "project_qc_stage.csv")
  if (!file.exists(stage_qc_path)) {
    stop("Missing staged project QC for ", project)
  }
  project_qc <- read.csv(stage_qc_path, stringsAsFactors = FALSE)
  genus_mask <- annotated_mask(project_taxonomy[, "Genus"])
  abundance <- colSums(seqtab)
  characterized <- project_sequences %in% rownames(taxonomy_union)
  characterized_read_fraction <- if (any(characterized)) {
    sum(abundance[characterized]) / sum(abundance)
  } else {
    0
  }
  genus_fraction_characterized <- if (any(characterized)) {
    mean(genus_mask[characterized])
  } else {
    0
  }
  qc_additions <- data.frame(
    phylum_annotated_fraction = mean(annotated_mask(project_taxonomy[, "Phylum"])),
    class_annotated_fraction = mean(annotated_mask(project_taxonomy[, "Class"])),
    order_annotated_fraction = mean(annotated_mask(project_taxonomy[, "Order"])),
    family_annotated_fraction = mean(annotated_mask(project_taxonomy[, "Family"])),
    genus_annotated_fraction = mean(genus_mask),
    genus_annotated_fraction_characterized = genus_fraction_characterized,
    genus_annotated_read_fraction = if (any(genus_mask)) {
      sum(abundance[genus_mask]) / sum(abundance)
    } else {
      0
    },
    taxonomy_classifier = "DADA2_assignTaxonomy",
    taxonomy_reference = basename(reference_fasta),
    taxonomy_scope = if (length(sequences) == length(all_sequences)) {
      "ALL_UNION_ASVS"
    } else {
      paste0("TOP_", length(sequences), "_ASVS_BY_READ_ABUNDANCE")
    },
    taxonomy_characterized_read_fraction = characterized_read_fraction,
    taxonomy_status = if (
      characterized_read_fraction >= 0.8 &&
        genus_fraction_characterized >= 0.2
    ) {
      "PASS_ABUNDANCE_BOUNDED"
    } else {
      "REVIEW_LOW_GENUS_ASSIGNMENT"
    },
    stringsAsFactors = FALSE
  )
  project_qc <- cbind(project_qc, qc_additions)
  project_qc$qc_status <- if (
    project_qc$samples_filtered[[1]] >=
      ceiling(0.95 * project_qc$samples_requested[[1]]) &&
      project_qc$median_filtered_to_merged[[1]] >= 0.4 &&
      project_qc$final_input_retention[[1]] >= 0.3 &&
      startsWith(project_qc$taxonomy_status[[1]], "PASS")
  ) "PASS" else "REVIEW"
  write.csv(
    project_qc,
    file.path(project_dir, "project_qc.csv"),
    row.names = FALSE
  )
  qc_rows[[index]] <- project_qc
}

all_qc_columns <- unique(unlist(lapply(qc_rows, names)))
qc_rows <- lapply(qc_rows, function(frame) {
  missing_columns <- setdiff(all_qc_columns, names(frame))
  for (column in missing_columns) {
    frame[[column]] <- NA
  }
  frame[, all_qc_columns, drop = FALSE]
})
shared_qc <- do.call(rbind, qc_rows)
write.csv(
  shared_qc,
  file.path(taxonomy_dir, "shared_taxonomy_qc.csv"),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(taxonomy_dir, "session_info.txt")
)
say("QC complete; overall_status=", paste(shared_qc$qc_status, collapse = ","))
