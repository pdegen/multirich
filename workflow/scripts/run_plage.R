#!/usr/bin/env Rscript

run_plage <- function(norm_countfile, gmtfile, outfile, convfile, control_tag, treat_tag, qval) {

    counts <- read.csv(norm_countfile, row.names = 1)

    ### Convert rownames to SYMBOL ###
    conv <- read.csv(convfile)
    idx <- match(rownames(counts), conv$ENSEMBL)
    symbols <- conv$SYMBOL[idx]
    # Keep original ENSEMBL IDs where SYMBOL is missing
    symbols[is.na(symbols) | symbols == ""] <- rownames(counts)[is.na(symbols) | symbols == ""]
    # Make symbols unique (if necessary)
    #rownames(counts) <- make.unique(symbols)
    counts$SYMBOL <- symbols
    row.names(counts) <- NULL
    print(paste("Removing", sum(duplicated(counts$SYMBOL)), "duplicated genes"))
    counts <- counts |> filter(!duplicated(counts$SYMBOL)) |> column_to_rownames("SYMBOL")

    ### Define groups ###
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

    group <- factor(
        c(
        rep("control", length(control_cols)),
        rep("treat", length(treat_cols))
        ),
        levels = c("control", "treat")
    )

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

    res_plage <- tmodPLAGEtest(row.names(counts), counts, group=group, qval=1, mset = my_modules)
    res_plage <- res_plage |> rename(pvalue=P.Value, p.adj=adj.P.Val, enrichmentScore=D)
    write.csv(res_plage, outfile)
}


if (!interactive()) {

    suppressPackageStartupMessages(library(tmod))
    suppressPackageStartupMessages(library(optparse))
    suppressPackageStartupMessages(library(dplyr))
    suppressPackageStartupMessages(library(tibble))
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

    if (length(args) < 6 || length(args) > 7) {
        stop("Usage: Rscript run_plage.R <norm_countfile> <gmtfile> <outfile> <convfile> <control_tag> <treat_tag> [--qval]")
    }

    norm_countfile <- args[1]
    gmtfile     <- args[2]
    outfile     <- args[3]
    convfile    <- args[4]
    control_tag <- args[5]
    treat_tag   <- args[6]
    qval        <- opt$options$qval

    run_plage(norm_countfile, gmtfile, outfile, convfile, control_tag, treat_tag, qval)
}