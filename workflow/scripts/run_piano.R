#!/usr/bin/env Rscript

run_piano <- function(deafile, metric, gmtfile, outfile, nPerm=1000, geneSetStat="page", gsSizeLim=c(10,500)) {

    gmt <- loadGSC(gmtfile)
    dea <- read.csv(deafile, row.names=1)
    print(paste("Remvoing", sum(duplicated(dea$SYMBOL)), "duplicate genes"))
    dea <- dea[!duplicated(dea$SYMBOL), ]
    res <- runGSA(geneLevelStats = setNames(dea[[metric]], dea$SYMBOL), geneSetStat = geneSetStat, gsc=gmt, nPerm=nPerm, gsSizeLim=gsSizeLim)
    restab <- GSAsummaryTable(res)
    tab <- data.frame(restab$Name) |> dplyr::rename(ID = restab.Name)
    tab$score <- restab$"Stat (dist.dir)"
    tab$p.adj <- pmin(restab$"p adj (dist.dir.up)", restab$"p adj (dist.dir.dn)", na.rm = TRUE)
    write.csv(tab, outfile, row.names=FALSE)
}


if (!interactive()) {

    suppressPackageStartupMessages(library(piano))
    suppressPackageStartupMessages(library(optparse))
    suppressPackageStartupMessages(library(dplyr))
    source("scripts/utils.R")

    option_list <- list(
    make_option(c("-n", "--nperm"),
                type = "numeric",
                default = 1000,
                help = "Optional nPermutations. [default: %default]"),
    make_option(c("-g", "--geneSetStat"),
                type = "character",
                default = "page",
                help = "Optional gene set statistic. [default: %default]")
    )

    opt <- parse_args(OptionParser(option_list = option_list),
                    positional_arguments = TRUE)

    args <- opt$args

    if (length(args) < 4 || length(args) > 5) {
        stop("Usage: Rscript run_piano.R <deseq2_file> <metric> <gmtfile> <outfile> [--qval]")
    }

    deafile     <- args[1]
    metric      <- args[2]
    gmtfile     <- args[3]
    outfile     <- args[4]
    nPerm     <- opt$options$nperm
    geneSetStat     <- opt$options$geneSetStat

    run_piano(deafile, metric, gmtfile, outfile, geneSetStat=geneSetStat, nPerm=nPerm)
}