#!/usr/bin/env Rscript

run_camerapr <- function(norm_counts_file, deafile, metric, gmtfile, outfile, control_tag, terat_tag, gsSizeLim=c(10,500)) {

    dea <- read.csv(deafile, row.names=1)
    print(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicate genes"))
    stat <- setNames(dea[[metric]], dea$SYMBOL)

    gmt <- readLines(gmtfile)

    # Parse GMT into a named list
    gene_sets <- lapply(gmt, function(x) {
        strsplit(x, "\t")[[1]][-c(1, 2)]
    })

    names(gene_sets) <- vapply(gmt, function(x) {
        strsplit(x, "\t")[[1]][1]
    }, character(1))

    index <- limma::ids2indices(
        gene_sets,
        identifiers = names(stat),
        remove.empty = TRUE
    )

    minsize <- gsSizeLim[1]
    maxsize <- gsSizeLim[2]

    index <- index[
        lengths(index) >= minsize &
        lengths(index) <= maxsize
    ]

    norm_counts <- read.csv(norm_counts_file, row.names=1)
    sample_names <- colnames(norm_counts)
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
    norm_counts <- norm_counts[, selected_cols, drop = FALSE]

    sample_info <- data.frame(
    condition = factor(
        c(
        rep("control", length(control_cols)),
        rep("treat", length(treat_cols))
        ),
        levels = c("control", "treat")
    ),
    row.names = colnames(norm_counts)
    )

    design <- model.matrix(~ condition, data = sample_info)
    log_expr <- log2(norm_counts + 1)

    # Estimate gene correlation using non-preranked camera
    camera_results <- limma::camera(
        y = log_expr,
        index = index,
        design = design,
        contrast = 2,
        inter.gene.cor = NA
    )

    rho <- camera_results$Correlation

    # Use pre-ranked camera with estimated gene correlations
    rho <- setNames(camera_results$Correlation, rownames(camera_results))
    rho <- rho[names(index)]
    stopifnot(!anyNA(rho))

    camerapr_results <- limma::cameraPR(
        statistic = stat,
        index = index,
        use.ranks = FALSE,
        inter.gene.cor = rho
    )
    camerapr_results <- camerapr_results |> dplyr::mutate(score = ifelse(Direction == "Up", -1, 1) * log10(PValue)) |> dplyr::rename(p.adj = FDR)
    camerapr_results$PValue <- NULL
    camerapr_results$Direction <- NULL
    write.csv(camerapr_results, outfile, row.names=TRUE)
}

if (!interactive()) {

    suppressPackageStartupMessages(library(limma))
    suppressPackageStartupMessages(library(optparse))
    suppressPackageStartupMessages(library(dplyr))
    source("scripts/utils.R")

    option_list <- list(
    make_option(c("-l", "--minsize"),
                type = "numeric",
                default = 10,
                help = "Optional min gene set size. [default: %default]"),
    make_option(c("-u", "--maxsize"),
                type = "numeric",
                default = 500,
                help = "Optional max gene set size. [default: %default]")
    )

    opt <- parse_args(OptionParser(option_list = option_list),
                    positional_arguments = TRUE)

    args <- opt$args

    if (length(args) < 7 || length(args) > 9) {
        stop("Usage: Rscript run_camerapr.R <norm counts file> <deseq2_file> <metric> <gmtfile> <outfile> [--qval]")
    }

    norm_counts_file     <- args[1]
    deafile     <- args[2]
    metric      <- args[3]
    gmtfile     <- args[4]
    outfile     <- args[5]
    control_tag <- args[6]
    treat_tag   <- args[7]
    minsize     <- opt$options$minsize
    maxsize     <- opt$options$maxsize

    run_camerapr(norm_counts_file, deafile, metric, gmtfile, outfile, control_tag, terat_tag, gsSizeLim=c(minsize, maxsize))
}