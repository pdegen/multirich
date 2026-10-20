read_gmt <- function(file, col_number_where_genes_start, drop_duplicates=TRUE) {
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