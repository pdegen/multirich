#!/usr/bin/env Rscript

script_path <- normalizePath(
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
)
script_dir <- dirname(script_path)
source(file.path(script_dir, "utils.R"))

run_fgsea <- function(deafile, metric, gmtfile, outfile, gsSizeLim=c(10,500), seed=42) {
    set.seed(seed)
    gs <- read_gmt(gmtfile)
    dea <- read.csv(deafile, row.names=1)
    futile.logger::flog.info(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicate genes"), name=logname)
    dea <- dea[!duplicated(dea$SYMBOL), ]
    rankings <- dea[[metric]]
    rankings <- setNames(rankings, dea[["SYMBOL"]])
    fgseaMultilevelRes <- fgseaMultilevel(gs, rankings, minSize=gsSizeLim[1], maxSize=gsSizeLim[2])
    fgseaMultilevelRes <- fgseaMultilevelRes[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ",")]
    fgseaMultilevelRes <- fgseaMultilevelRes |> dplyr::rename(p.adj = padj, ID=pathway)
    write.csv(fgseaMultilevelRes, outfile, row.names=FALSE, na="")
    futile.logger::flog.info("Done", name=logname)
}

if (!interactive()) {

    suppressPackageStartupMessages(library(fgsea))
    suppressPackageStartupMessages(library(optparse))
    suppressPackageStartupMessages(library(dplyr))
    #source("scripts/utils.R")

    option_list <- list(
    make_option(c("-l", "--minsize"),
                type = "numeric",
                default = 10,
                help = "Optional min gene set size. [default: %default]"),
    make_option(c("-u", "--maxsize"),
                type = "numeric",
                default = 500,
                help = "Optional max gene set size. [default: %default]"),
    make_option(c("-s", "--seed"),
                type = "numeric",
                default = 42,
                help = "Optional seed. [default: %default]")
    )

    opt <- parse_args(OptionParser(option_list = option_list),
                    positional_arguments = TRUE)

    args <- opt$args

    if (length(args) < 4 || length(args) > 6) {
        stop("Usage: Rscript run_fgsea.R <deseq2_file> <metric> <gmtfile> <outfile>")
    }

    deafile     <- args[1]
    metric      <- args[2]
    gmtfile     <- args[3]
    outfile     <- args[4]
    minsize     <- opt$options$minsize
    maxsize     <- opt$options$maxsize
    seed        <- opt$options$seed

    logname <- substr(tools::file_path_sans_ext(basename(outfile)), 5, nchar(tools::file_path_sans_ext(basename(outfile))))
    setup_logger(savepath = dirname(outfile), name=logname)

    run_fgsea(deafile, metric, gmtfile, outfile, gsSizeLim=c(minsize, maxsize), seed=seed)
}