#!/usr/bin/env Rscript

run_cerno <- function(deafile, metric, gmtfile, outfile, qval) {

    dea <- read.csv(deafile, row.names = 1)
    print(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicated genes"))
    dea <- dea |> filter(!duplicated(dea$SYMBOL))  # TO DO: use keytype

    # CERNO: only ranks matter, no other statistic
    ranked_genes <- dea[order(dea[[metric]]), ]$SYMBOL

    warning("Assume genes start in col 4 in gmt file")
    gene_sets <- read_gmt(gmtfile, 4) # STRING GMT file: name, subont, description. genes start col 4.

    # Create tmod gene-set object
    my_modules <- makeTmodGS(
        gs = data.frame(
            ID = names(gene_sets),
            Title = names(gene_sets)
        ),
        gs2gene = gene_sets
    )

    res <- tmodCERNOtest(
        l = ranked_genes,
        mset = my_modules,
        qval = qval
    )

    warning("TO DO: Check if AUC can be interpreted as an enrichment score")
    res <- res |> rename(c(pvalue="P.Value", p.adj="adj.P.Val", enrichmentScore="AUC"))

    write.csv(res, outfile)
}


if (!interactive()) {

    suppressPackageStartupMessages(library(tmod))
    suppressPackageStartupMessages(library(optparse))
    suppressPackageStartupMessages(library(dplyr))
    source("scripts/utils.R")

    option_list <- list(
    make_option(c("-q", "--qval"),
                type = "numeric",
                default = 1,
                help = "Optional q-value threshold. [default: %default]")
    )

    opt <- parse_args(OptionParser(option_list = option_list),
                    positional_arguments = TRUE)

    args <- opt$args

    if (length(args) < 4 || length(args) > 5) {
    stop("Usage: Rscript run_cerno.R <deseq2_file> <metric> <gmtfile> <outfile> [--qval]")
    }

    deafile     <- args[1]
    metric      <- args[2]
    gmtfile     <- args[3]
    outfile     <- args[4]
    qval     <- opt$options$qval

    run_cerno(deafile, metric, gmtfile, outfile, qval)
}