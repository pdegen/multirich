#!/usr/bin/env Rscript

script_path <- normalizePath(
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
)
script_dir <- dirname(script_path)
source(file.path(script_dir, "utils.R"))

gmt2index <- function(gmtfile, identifiers, gsSizeLim=c(10,500)) {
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
        identifiers = identifiers,
        remove.empty = TRUE
    )

    minsize <- gsSizeLim[1]
    maxsize <- gsSizeLim[2]

    index[
        lengths(index) >= minsize &
        lengths(index) <= maxsize
    ]
}

run_camera_voom <- function(counts_file, deafile, metric, gmtfile, outfile, control_tag, terat_tag, gsSizeLim=c(10,500)) {
    suppressPackageStartupMessages(library(edgeR))

    dea <- read.csv(deafile, row.names=1)

    print(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicate genes"))
    dea <- dea[!duplicated(dea$SYMBOL), ]

    index <- gmt2index(gmtfile, identifiers=dea$SYMBOL, gsSizeLim=gsSizeLim)

    counts <- read.csv(counts_file, row.names=1)
    counts <- counts[row.names(dea), ]
    counts_design <- get_counts_design(counts, control_tag, treat_tag)
    counts <- counts_design$counts
    design <- counts_design$design

    # Filter lowly expressed genes
    dge <- DGEList(counts = counts)
    keep <- filterByExpr(dge, design)
    dge <- dge[keep, , keep.lib.sizes = FALSE]

    # TMM normalization
    dge <- normLibSizes(dge)

    # LogCPM transformation + precision weights
    v <- voom(dge, design, plot = FALSE)
    rho <- interGeneCorrelation(v$E, design)$correlation
    print(paste("Mean inter-gene correlation:", round(rho, 5)))

    if (metric == "none") {
        camera_results <- limma::camera(
            v,
            index = index,
            design = design,
            contrast = 2,
            inter.gene.cor = rho # NA will estimate for each gene set: very conservative, no hits. use default 0.1 or estimate from interGeneCorrelation
        )
    } else {
        stat <- setNames(dea[[metric]], dea$SYMBOL)
        camera_results <- limma::cameraPR(
            statistic = stat,
            index = index,
            use.ranks = FALSE,
            inter.gene.cor = rho
        )
    }

    camera_results <- camera_results |> dplyr::mutate(score = ifelse(Direction == "Up", -1, 1) * log10(PValue)) |> dplyr::rename(p.adj = FDR)
    camera_results$PValue <- NULL
    camera_results$Direction <- NULL
    camera_results$inter.gene.cor <- ""
    camera_results$inter.gene.cor[1] <- as.character(rho) # save mean corr once to save disk space
    write.csv(camera_results, outfile, row.names=TRUE, na="")
}

# Not used
run_camera_deseq2 <- function(norm_counts_file, deafile, metric, gmtfile, outfile, control_tag, terat_tag, gsSizeLim=c(10,500)) {

    dea <- read.csv(deafile, row.names=1)
    norm_counts <- read.csv(norm_counts_file, row.names=1)

    print(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicate genes"))
    dea <- dea[!duplicated(dea$SYMBOL), ]
    norm_counts <- norm_counts[row.names(dea), ]

    stat <- setNames(dea[[metric]], dea$SYMBOL)
    index <- gmt2index(gmtfile, identifiers=names(stat), gsSizeLim=gsSizeLim)

    normcounts_design <- get_counts_design(norm_counts, control_tag, treat_tag)
    norm_counts <- normcounts_design$counts
    design <- normcounts_design$design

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

    camera_results <- limma::cameraPR(
        statistic = stat,
        index = index,
        use.ranks = FALSE,
        inter.gene.cor = rho
    )
    camera_results <- camera_results |> dplyr::mutate(score = ifelse(Direction == "Up", -1, 1) * log10(PValue)) |> dplyr::rename(p.adj = FDR)
    camera_results$PValue <- NULL
    camera_results$Direction <- NULL
    write.csv(camera_results, outfile, row.names=TRUE)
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
        stop("Usage: Rscript run_camera.R <counts file> <deseq2_file> <metric> <gmtfile> <outfile> [--qval]")
    }

    counts_file <- args[1] # TO DO: make optional
    deafile     <- args[2]
    metric      <- args[3]
    gmtfile     <- args[4]
    outfile     <- args[5]
    control_tag <- args[6] # TO DO: make optional
    treat_tag   <- args[7] # TO DO: make optional
    minsize     <- opt$options$minsize
    maxsize     <- opt$options$maxsize

    run_camera_voom(counts_file, deafile, metric, gmtfile, outfile, control_tag, terat_tag, gsSizeLim=c(minsize, maxsize))
}