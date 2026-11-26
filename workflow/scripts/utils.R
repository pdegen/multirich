read_gmt <- function(file, col_number_where_genes_start=3, drop_duplicates=TRUE) {
    lines <- readLines(file, warn = FALSE)

    sets <- lapply(strsplit(lines, "\t", fixed = TRUE), function(x) {
        x[-seq(1, col_number_where_genes_start)]
    })

    names(sets) <- vapply(
        strsplit(lines, "\t", fixed = TRUE),
        `[`, character(1), 1
    )

    if (drop_duplicates) {
      print(paste("Dropping", sum(duplicated(names(sets))), "duplicate gene sets"))
      sets <- sets[!duplicated(names(sets))]
    }

    sets
}

# Simple control vs treat design matrix
get_counts_design <- function(counts, control_tag, treat_tag) {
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

    list(counts=counts, design=model.matrix(~ condition, data = sample_info))
}

setup_logger <- function(savepath, name, overwrite=TRUE) {

    logpath <- file.path(savepath, "log")
    dir.create(logpath, recursive = TRUE, showWarnings = FALSE)

    logfile <- file.path(logpath, paste0("log.", name, ".txt"))

    if (overwrite & file.exists(logfile)) {
        file.remove(logfile)
    }

    futile.logger::flog.appender(
        futile.logger::appender.file(logfile),
        name = name
    )

    futile.logger::flog.layout(
        futile.logger::layout.format(
            "~t | ~l | ~m"
        ),
        name = name
    )

    futile.logger::flog.threshold(
        futile.logger::DEBUG,
        name = name
    )
}