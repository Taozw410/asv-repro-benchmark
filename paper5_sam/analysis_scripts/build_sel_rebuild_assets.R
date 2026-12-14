#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: Rscript build_sel_rebuild_assets.R <validation_root> <rebuild_root>")
}

validation_root <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
rebuild_root <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
figure_dir <- file.path(rebuild_root, "02_Figures")
data_dir <- file.path(rebuild_root, "03_Data_Summary")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

project_summary <- read.csv(
  file.path(
    validation_root,
    "candidate_scan_final",
    "sel_validation_candidate_project_summary.csv"
  ),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
sample_counts <- read.csv(
  file.path(
    validation_root,
    "candidate_scan_final",
    "sel_validation_candidate_sample_counts.csv"
  ),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
support <- read.csv(
  file.path(
    validation_root,
    "candidate_scan_final",
    "consolidated_candidate_support.csv"
  ),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
qc <- read.csv(
  file.path(
    validation_root,
    "shared_taxonomy",
    "shared_taxonomy_qc.csv"
  ),
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

candidate_order <- c(
  "75f589d1c98e96ac",
  "ab7b614ee54e5a82",
  "d1918b1795fed4dc",
  "36cbb340d202d9c6"
)
candidate_labels <- c(
  "75f589d1c98e96ac" = "75f589",
  "ab7b614ee54e5a82" = "ab7b61",
  "d1918b1795fed4dc" = "d1918b",
  "36cbb340d202d9c6" = "36cbb3"
)
project_colors <- c(
  "PRJNA1512464" = "#1F4E79",
  "PRJNA1410387" = "#D97706",
  "PRJNA1499978" = "#2E7D32",
  "PRJNA1294414" = "#8C564B"
)

post <- project_summary[project_summary$stage == "postchimera", ]
post$candidate_label <- unname(
  candidate_labels[match(post$candidate_id, names(candidate_labels))]
)
post$project_color <- unname(
  project_colors[match(post$project, names(project_colors))]
)

write.csv(
  qc,
  file.path(data_dir, "four_project_quality_control.csv"),
  row.names = FALSE
)
write.csv(
  support,
  file.path(data_dir, "consolidated_candidate_support.csv"),
  row.names = FALSE
)

exact_samples <- sample_counts[
  sample_counts$stage == "postchimera" &
    sample_counts$exact_count > 0,
]
write.csv(
  exact_samples,
  file.path(data_dir, "exact_positive_samples.csv"),
  row.names = FALSE
)

open_png <- function(filename, width = 2400, height = 1800) {
  png(
    filename = file.path(figure_dir, paste0(filename, ".png")),
    width = width,
    height = height,
    res = 300,
    family = "sans"
  )
}

close_device <- function() {
  dev.off()
}

## Figure 1. Design and evidence flow ---------------------------------------
box <- function(x, y, w, h, title, detail, fill) {
  rect(
    x - w / 2, y - h / 2, x + w / 2, y + h / 2,
    col = fill, border = "#4A4A4A", lwd = 1.2
  )
  text(x, y + h * 0.19, title, font = 2, cex = 0.92)
  text(x, y - h * 0.16, detail, cex = 0.68)
}

arrow_between <- function(x1, y1, x2, y2) {
  arrows(x1, y1, x2, y2, length = 0.07, lwd = 1.3, col = "#4A4A4A")
}

plot_figure1 <- function() {
  par(mar = c(0, 0, 0, 0), family = "sans")
  plot.new()
  plot.window(xlim = c(0, 100), ylim = c(0, 100))
  box(
    50, 86, 44, 12, "45-project discovery",
    "315,681 nonzero ASV records\n290,616 unique original sequences",
    "#EAF2F8"
  )
  box(
    24, 61, 38, 13, "Raw ASV identity",
    "4,941 shared in at least 3 projects\n1,785 after design + sample support",
    "#EAF2F8"
  )
  box(
    76, 61, 40, 13, "Standardized window identity",
    "all fully covered records re-mapped\n2,479 after support re-count",
    "#E2F0D9"
  )
  arrow_between(42, 81.5, 30, 67.8)
  arrow_between(58, 81.5, 70, 67.8)

  box(
    50, 37, 48, 13, "Null A + Null B + BH/BY",
    "0 corrected recurrence labels\n4 unadjusted expanded-domain sequences",
    "#FFF2CC"
  )
  arrow_between(22, 54, 40, 43.8)
  arrow_between(78, 54, 60, 43.8)

  box(
    28, 14, 38, 13, "Three independent projects",
    "96 + 52 + 8 BioSamples\n338F/806R full 407-bp matching",
    "#FCE4D6"
  )
  box(
    76, 14, 38, 13, "Technical sensitivity",
    "33 runs, one BioSample accession\n341F/805R observable 404-bp suffix",
    "#FCE4D6"
  )
  arrow_between(40, 30.5, 33, 20.8)
  arrow_between(60, 30.5, 67, 20.8)
}

open_png("Figure_1", 2400, 1900)
plot_figure1()
close_device()
pdf(file.path(figure_dir, "Figure_1.pdf"), width = 8, height = 6.3, family = "sans")
plot_figure1()
dev.off()

## Figure 2. Exact-positive BioSamples by project and candidate --------------
positive <- post[post$exact_positive_biosamples > 0, ]
project_levels <- names(project_colors)
open_png("Figure_2", 2400, 1900)
par(mar = c(7, 8, 2.5, 2), family = "sans")
plot(
  NA,
  xlim = c(0.5, length(candidate_order) + 0.5),
  ylim = c(0.5, 9.5),
  axes = FALSE,
  xlab = "",
  ylab = "",
  main = "Exact-positive BioSamples in completed projects"
)
abline(h = seq(1, 9), col = "#E6E6E6", lwd = 0.7)
axis(1, at = seq_along(candidate_order),
     labels = candidate_labels[candidate_order], tick = FALSE, cex.axis = 1.0)
axis(2, at = 1:4, labels = project_levels, las = 1, cex.axis = 0.72)

for (i in seq_along(project_levels)) {
  project <- project_levels[i]
  subset <- positive[positive$project == project, ]
  if (nrow(subset) == 0) next
  x <- match(subset$candidate_id, candidate_order)
  y <- i + ifelse(project == "PRJNA1294414", 0.17, 0)
  points(
    x,
    rep(y, length(x)),
    pch = ifelse(project == "PRJNA1294414", 1, 21),
    bg = project_colors[project],
    col = project_colors[project],
    cex = 1.6,
    lwd = 1.8
  )
  if (project == "PRJNA1294414") {
    labels <- paste0(subset$exact_positive_biosamples, " technical")
  } else {
    labels <- ifelse(
      subset$exact_positive_biosamples == 1,
      "1 BioSample",
      paste0(subset$exact_positive_biosamples, " BioSamples")
    )
  }
  text(x, rep(y - 0.27, length(x)), labels, cex = 0.78, col = "#333333")
}
mtext("Project", side = 2, line = 5.2, cex = 0.9)
close_device()

pdf(file.path(figure_dir, "Figure_2.pdf"), width = 8, height = 6.3, family = "sans")
par(mar = c(7, 8, 2.5, 2), family = "sans")
plot(
  NA,
  xlim = c(0.5, length(candidate_order) + 0.5),
  ylim = c(0.5, 9.5),
  axes = FALSE,
  xlab = "",
  ylab = "",
         main = "Exact-positive BioSamples in completed projects"
)
abline(h = seq(1, 9), col = "#E6E6E6", lwd = 0.7)
axis(1, at = seq_along(candidate_order),
     labels = candidate_labels[candidate_order], tick = FALSE, cex.axis = 1.0)
axis(2, at = 1:4, labels = project_levels, las = 1, cex.axis = 0.72)
for (i in seq_along(project_levels)) {
  project <- project_levels[i]
  subset <- positive[positive$project == project, ]
  if (nrow(subset) == 0) next
  x <- match(subset$candidate_id, candidate_order)
  y <- i + ifelse(project == "PRJNA1294414", 0.17, 0)
  points(x, rep(y, length(x)), pch = ifelse(project == "PRJNA1294414", 1, 21),
         bg = project_colors[project], col = project_colors[project],
         cex = 1.6, lwd = 1.8)
  if (project == "PRJNA1294414") {
    labels <- paste0(subset$exact_positive_biosamples, " technical")
  } else {
    labels <- ifelse(
      subset$exact_positive_biosamples == 1,
      "1 BioSample",
      paste0(subset$exact_positive_biosamples, " BioSamples")
    )
  }
  text(x, rep(y - 0.27, length(x)), labels, cex = 0.78, col = "#333333")
}
mtext("Project", side = 2, line = 5.2, cex = 0.9)
dev.off()

## Figure 3. Exact relative abundance ---------------------------------------
abundance <- exact_samples
abundance$relative_percent <- abundance$exact_relative_abundance * 100
abundance$candidate_label <- unname(
  candidate_labels[match(abundance$candidate_id, names(candidate_labels))]
)
abundance$x <- match(abundance$candidate_id, candidate_order)

plot_abundance <- function() {
  par(mar = c(6, 7, 2.5, 2), family = "sans")
  ylim <- range(abundance$relative_percent, na.rm = TRUE) * c(0.6, 1.7)
  plot(
    NA,
    xlim = c(0.5, length(candidate_order) + 0.5),
    ylim = log10(ylim),
    axes = FALSE,
    xlab = "",
    ylab = "Exact relative abundance (%)",
    main = "Sample-level candidate abundance"
  )
  abline(h = log10(c(0.01, 0.02, 0.05)), col = "#E6E6E6", lty = 1)
  axis(1, at = seq_along(candidate_order),
       labels = candidate_labels[candidate_order], tick = FALSE)
  ticks <- c(0.01, 0.02, 0.05)
  axis(2, at = log10(ticks), labels = sprintf("%.2f", ticks), las = 1)
  for (project in names(project_colors)) {
    subset <- abundance[abundance$project == project, ]
    if (nrow(subset) == 0) next
    jitter <- seq(-0.07, 0.07, length.out = nrow(subset))
    points(
      subset$x + jitter,
      log10(subset$relative_percent),
      pch = ifelse(project == "PRJNA1294414", 1, 21),
      bg = project_colors[project],
      col = project_colors[project],
      cex = 1.35,
      lwd = 1.6
    )
  }
  legend(
    "topright",
    legend = names(project_colors),
    pt.bg = unname(project_colors),
    pch = c(21, 21, 21, 1),
    col = unname(project_colors),
    pt.cex = 1.15,
    bty = "n",
    cex = 0.78
  )
}

open_png("Figure_3", 2400, 1900)
plot_abundance()
close_device()
pdf(file.path(figure_dir, "Figure_3.pdf"), width = 8, height = 6.3, family = "sans")
plot_abundance()
dev.off()

## Figure 4. Evidence boundary matrix ---------------------------------------
evidence <- data.frame(
  candidate = candidate_order,
  cross_project = c(1, 1, 1, 0),
  project_repeat = c(1, 1, 1, 0),
  primary_recurrence = c(1, 0, 0, 0),
  low_abundance = c(1, 1, 1, NA),
  environmental_evidence = c(NA, NA, NA, NA),
  genus_resolution = c(0, 0, 1, 0),
  stringsAsFactors = FALSE
)

symbol_for <- function(value) {
  if (is.na(value)) return(c(pch = 2, col = "#D97706"))
  if (value == 1) return(c(pch = 21, col = "#1F4E79"))
  c(pch = 4, col = "#8C564B")
}

plot_evidence <- function() {
  columns <- c(
    "cross_project", "project_repeat", "primary_recurrence",
    "low_abundance", "environmental_evidence", "genus_resolution"
  )
  labels <- c(
    "Cross-project\ndetection", "At least 2 positive\nin one project", "Primary\ncriterion",
    "Low relative\nabundance", "Environmental\nevidence", "Genus\nassigned"
  )
  par(mar = c(7, 7.5, 5.5, 2), family = "sans")
  plot(
    NA,
    xlim = c(0.5, length(columns) + 0.5),
    ylim = c(0.5, length(candidate_order) + 0.5),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "Ecological evidence boundary"
  )
  abline(v = seq(0.5, length(columns) + 0.5, 1), col = "#D9D9D9")
  abline(h = seq(0.5, length(candidate_order) + 0.5, 1), col = "#D9D9D9")
  axis(1, at = seq_along(columns), labels = labels, las = 2,
       tick = FALSE, cex.axis = 0.78)
  axis(2, at = rev(seq_along(candidate_order)),
       labels = candidate_labels[candidate_order],
       las = 1, tick = FALSE)
  for (row_index in seq_along(candidate_order)) {
    y <- rev(seq_along(candidate_order))[row_index]
    for (col_index in seq_along(columns)) {
      value <- evidence[row_index, columns[col_index]]
      symbol <- symbol_for(value)
      points(col_index, y, pch = as.integer(symbol["pch"]),
             bg = symbol["col"], col = symbol["col"], cex = 1.8, lwd = 1.8)
    }
  }
  legend(
    "top",
    inset = c(0, -0.15),
    horiz = TRUE,
    legend = c("supported", "not supported", "unresolved"),
    pch = c(21, 4, 2),
    col = c("#1F4E79", "#8C564B", "#D97706"),
    pt.bg = c("#1F4E79", NA, NA),
    bty = "n",
    cex = 0.78
  )
}

open_png("Figure_4", 2500, 1800)
plot_evidence()
close_device()
pdf(file.path(figure_dir, "Figure_4.pdf"), width = 8.4, height = 6, family = "sans")
plot_evidence()
dev.off()

cat("SEL rebuild assets complete\n")
