#!/usr/bin/env Rscript

run_deseq2 <- function(file, control_tag, treat_tag, outfile, do_plot, conv_table, keytype) {
  savedir <- dirname(outfile)
  rawname <- sub("\\.[^.]+$", "", basename(outfile))
  dir.create(savedir, recursive = TRUE, showWarnings = FALSE)

  if (control_tag == treat_tag) {
    stop("Control and treatment tags must be different.")
  }

  # Read gene count table; first column contains gene IDs
  if (grepl("\\.tsv$", file, ignore.case = TRUE)) {
    counts_df <- read.delim(file, row.names = 1, check.names = FALSE)
  } else {
    counts_df <- read.csv(file, row.names = 1, check.names = FALSE)
  }
  if (anyDuplicated(rownames(counts_df))) {
    dup_rows <- duplicated(rownames(counts_df))
    message("Removing ", sum(dup_rows), " duplicate row(s) from counts.")
    counts_df <- counts_df[!dup_rows, , drop = FALSE]
  }
  counts <- as.matrix(counts_df)
  storage.mode(counts) <- "numeric"

  if (anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0)) {
    stop("Counts must be finite, non-negative numbers.")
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

  design <- model.matrix(~ condition, data = sample_info)
  # Filter genes with very low counts
  keep <- edgeR::filterByExpr(
    y = round(as.matrix(counts)),
    design = design
  )

  dds <- DESeqDataSetFromMatrix(
    countData = round(as.matrix(counts))[keep, , drop = FALSE],
    colData = sample_info,
    design = ~ condition
  )
  
  counts <- counts[keep, ]

  #dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", "treat", "control"))
  res <- res[order(res$padj, na.last = TRUE), ]
  stat <- res$stat
  res <- lfcShrink(dds=dds, coef=2, type="apeglm")
  res <- res[order(res$padj, na.last = TRUE), ]
  res$stat <- stat

  norm_counts <- counts(dds, normalized = TRUE)
  norm_file <- sub("\\.(csv|tsv)$", ".norm.csv", file)
  if (!file.exists(norm_file))
    write.csv(norm_counts, norm_file)

  add_s2n <- TRUE
  if (add_s2n) {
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

  add_bws <- TRUE # 12 s for 18k genes, 70 samples per condition
  if (add_bws) {
    suppressPackageStartupMessages(library(BWStest))
    bws_results <- sapply(seq_len(nrow(counts)), function(i) {
      as.numeric(bws_test(
        as.numeric(counts[i, control_cols]),
        as.numeric(counts[i, treat_cols])
        )$statistic)
      }) 
    res$bws <- sign(res$log2FoldChange)*bws_results
  }

  add_msd <- TRUE
  if (add_msd) {
    # signed MSD. lfcShrink with apeglm returns Laplace-approxiamted posterior SD as lfcSE.
    res$CI_left  <- res$log2FoldChange - qnorm(0.975) * res$lfcSE
    res$CI_right <- res$log2FoldChange + qnorm(0.975) * res$lfcSE
    # res$msd <- with(res, ifelse(
    #     log2FoldChange > 0,
    #     ifelse(CI_left > 0, CI_left, log2FoldChange),
    #     ifelse(CI_right < 0, CI_right, log2FoldChange)
    # ))
    res$msd <- sign(res$log2FoldChange) * pmin(abs(res$log2FoldChange), abs(res$CI_left), abs(res$CI_right))
    res$CI_left <- NULL
    res$CI_right <- NULL
  }

  res$slp <- -sign(res$log2FoldChange) * log10(res$pvalue)
  res$pival <- -res$log2FoldChange * log10(res$pvalue)

  if (!is.null(conv_table) & file.exists(conv_table)) {
    print("Adding more gene identifiers")
    stopifnot(!is.null(keytype))
    conv <- read.csv(conv_table)
    res <- res |>
      as.data.frame() |>
      tibble::rownames_to_column(keytype) |>
      dplyr::left_join(
        conv |> dplyr::distinct(.data[[keytype]], .keep_all = TRUE),
        by = keytype
      ) |>
      dplyr::mutate(SYMBOL = dplyr::coalesce(SYMBOL, .data[[keytype]]))
  }

  res <- res |> rename(logFC=log2FoldChange)

  if ("ENSEMBL" %in% colnames(res)) {
    res <- res |> tibble::column_to_rownames("ENSEMBL")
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
  suppressPackageStartupMessages(library(optparse))
  suppressPackageStartupMessages(library(dplyr))
  suppressPackageStartupMessages(library(tibble))

  # Usage: Rscript deseq2_analysis.R counts.csv WT KO results.csv

  option_list <- list(
    make_option(c("-c", "--conv"),
                type = "character",
                default = NULL,
                help = "Optional gene converter csv file. Must specify keytype if not NULL. [default: %default]"),
    make_option(c("-p", "--plot"),
                action = "store_true",
                default = FALSE,
                help = "Generate diagnostic plots. [default: %default]"),
    make_option(c("-k", "--keytype"),
                type = "character",
                default = "ENSEMBL",
                help = "Specify input keytype. [default: %default]")
    )

  opt <- parse_args(OptionParser(option_list = option_list),
                    positional_arguments = TRUE)

  args <- opt$args

  if (length(args) < 4 || length(args) > 7) {
    stop("Usage: Rscript deseq2_analysis.R <count_file> <control_tag> <treat_tag> <outfile> [--plot] [-c conv.csv] [-k keytype]")
  }

  file        <- args[1]
  control_tag <- args[2]
  treat_tag   <- args[3]
  outfile     <- args[4]
  do_plot     <- opt$options$plot
  conv_table  <- opt$options$conv
  keytype     <- opt$options$keytype
  run_deseq2(file, control_tag, treat_tag, outfile, do_plot, conv_table, keytype)
}