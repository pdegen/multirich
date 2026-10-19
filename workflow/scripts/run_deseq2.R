#!/usr/bin/env Rscript

run_deseq2 <- function(file, control_tag, treat_tag, outfile, do_plot) {
  savedir <- dirname(outfile)
  rawname <- sub("\\.[^.]+$", "", basename(outfile))
  dir.create(savedir, recursive = TRUE, showWarnings = FALSE)

  if (control_tag == treat_tag) {
    stop("Control and treatment tags must be different.")
  }

  # Read gene count table; first column contains gene IDs
  counts_df <- read.csv(file, row.names = 1, check.names = FALSE)
  counts <- as.matrix(counts_df)
  storage.mode(counts) <- "numeric"

  if (anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0) || any(counts != floor(counts))) {
    stop("Counts must be finite, non-negative integers.")
  }

  # Identify control and treatment samples using column-name tags
  sample_names <- colnames(counts)
  control_cols <- grep(control_tag, sample_names, fixed = TRUE, value = TRUE)
  treat_cols   <- grep(treat_tag, sample_names, fixed = TRUE, value = TRUE)

  if (length(control_cols) == 0 || length(treat_cols) == 0) {
    stop("No samples found for control or treatment tag.")
  }

  if (length(intersect(control_cols, treat_cols)) > 0) {
    stop("Some sample names match both tags.")
  }

  # Keep only control and treatment samples
  selected_cols <- c(control_cols, treat_cols)
  counts <- counts[, selected_cols, drop = FALSE]

  sample_info <- data.frame(
    condition = factor(
      c(
        rep("control", length(control_cols)),
        rep("treat", length(treat_cols))
      ),
      levels = c("control", "treat")
    ),
    row.names = colnames(counts)
  )

  dds <- DESeqDataSetFromMatrix(
    countData = round(as.matrix(counts)),
    colData = sample_info,
    design = ~ condition
  )

  # Filter genes with very low counts
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", "treat", "control"))
  res <- res[order(res$padj, na.last = TRUE), ]
  stat <- res$stat
  res <- lfcShrink(dds=dds, coef=2, type="apeglm")
  res <- res[order(res$padj, na.last = TRUE), ]
  res$stat <- stat

  add_s2n <- TRUE
  if (add_s2n) {
    norm_counts <- counts(dds, normalized = TRUE)
    stopifnot(all(treat_cols %in% colnames(norm_counts)))
    stopifnot(all(control_cols %in% colnames(norm_counts)))
    s2n <- (rowMeans(norm_counts[, treat_cols, drop = FALSE]) -
            rowMeans(norm_counts[, control_cols, drop = FALSE])) /
          (matrixStats::rowSds(norm_counts[, treat_cols, drop = FALSE]) +
            matrixStats::rowSds(norm_counts[, control_cols, drop = FALSE]))

    res$s2n <- s2n[match(rownames(res), rownames(norm_counts))]
    res$s2n[!is.finite(res$s2n)] <- NA_real_
    stopifnot(cor(res$s2n, res$log2FoldChange, use = "complete.obs") > 0)
  }

  write.csv(
    as.data.frame(res),
    file = outfile
  )

  # Final dispersion estimates
  alpha_final <- dispersions(dds)

  # Gene-wise estimates before shrinkage toward the trend
  alpha_gene <- mcols(dds)$dispGeneEst

  # Fitted dispersion-mean trend
  alpha_fitted <- mcols(dds)$dispFit

  dispersion_table <- data.frame(
    gene_id = rownames(dds),
    dispersion_final = alpha_final,
    dispersion_gene_wise = alpha_gene,
    dispersion_fitted = alpha_fitted
  )

  dispersion_path <- file.path(savedir, paste0(rawname, "_dispersions.csv"))
  write.csv(
    dispersion_table,
    dispersion_path,
    row.names = FALSE
  )

    if (do_plot) {
      plot_path <- file.path(savedir, paste0(rawname, "_dispersions.png"))
      png(file=plot_path)
      plotDispEsts(dds)
      dev.off()
    }
  }


if (!interactive()) {

  suppressPackageStartupMessages(library(DESeq2))

  # Usage: Rscript deseq2_analysis.R counts.csv WT KO [outfile]
  args <- commandArgs(trailingOnly = TRUE)

  if (length(args) < 3 || length(args) > 5) {
    stop("Usage: Rscript deseq2_analysis.R <count_file> <control_tag> <treat_tag> [outfile] [plot]")
  }

  file        <- args[1]
  control_tag <- args[2]
  treat_tag   <- args[3]
  outfile    <- if (length(args) >= 4 && nzchar(args[4])) args[4] else "./DESeq2_results.csv"
  do_plot    <- if (length(args) >= 5 && nzchar(args[5])) args[5] == "plot" else FALSE

  run_deseq2(file, control_tag, treat_tag, outfile, do_plot)
}