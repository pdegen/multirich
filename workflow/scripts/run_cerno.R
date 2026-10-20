#!/usr/bin/env Rscript

tmodCERNOsigned <- function(l, mset, qval=1, ...) {
    # Enrichment toward the top and bottom of the list
    up   <- tmodCERNOtest(l, mset, qval, ...)
    down <- tmodCERNOtest(rev(l), mset, qval, ...)

    # Match modules by row name
    ids <- intersect(rownames(up), rownames(down))
    up   <- up[ids, , drop = FALSE]
    down <- down[ids, , drop = FALSE]

    # Correct across BOTH directions and ALL modules
    p_up   <- up$P.Value
    p_down <- down$P.Value
    q_all <- p.adjust(c(p_up, p_down), method = "BH")

    n <- length(ids)
    up$P.up   <- p_up
    up$P.down <- p_down
    up$FDR.up   <- q_all[seq_len(n)]
    up$FDR.down <- q_all[n + seq_len(n)]

    # Direction and signed effect size
    up$direction <- ifelse(
        up$AUC > 0.5, "up",
        ifelse(up$AUC < 0.5, "down", "none")
    )
    up$AUC.signed <- 2 * up$AUC - 1

    # FDR for the direction selected by the AUC
    up$FDR <- ifelse(
        up$direction == "up", up$FDR.up,
        ifelse(up$direction == "down", up$FDR.down, 1)
    )

    up[order(up$FDR), ]
}

run_cerno <- function(deafile, metric, gmtfile, outfile, qval) {

    dea <- read.csv(deafile, row.names = 1)
    print(paste("Removing", sum(duplicated(dea$SYMBOL)), "duplicated genes"))
    dea <- dea |> filter(!duplicated(dea$SYMBOL))  # TO DO: use keytype

    # CERNO: only ranks matter, no other statistic
    # CERNO has no directionality information. Use abs metric (or try tmodCERNOsigned)
    ranked_genes <- dea[rev(order(abs(dea[[metric]]))), ]$SYMBOL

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

    warning("CERNO AUC is unsigned score")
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