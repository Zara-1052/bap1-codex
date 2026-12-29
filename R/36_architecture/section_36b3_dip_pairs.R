# 36_architecture/section_36b3_dip_pairs.R
# Do the individual Dip-C pairs recover the published regional score?
# Unit  one deposited unisex pair within a passing mouse nucleus
# Inputs  36a1 grid, 36b1 S4 cells, 36b2 published scores, local GSE246785 pairs
# Outputs  36_architecture/tables/pairs_prefix/ or pairs_complete/ if available
# Working directory  research/R. Rscript 36_architecture/section_36b3_dip_pairs.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("36_architecture/megabases.R")
source("36_architecture/dip_pairs.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
cells <- readRDS(file.path(out, "cells.rds"))
published <- readRDS(file.path(out, "published.rds"))
work <- Sys.getenv("WORKROOT", "/data2/codex/work")
archive_path <- Sys.getenv("TAN_PAIRS", file.path(work, "scratch/architecture/part"))
full <- file.size(archive_path) == 29511305995
destination <- file.path(out, if (full) "pairs_complete" else "pairs_prefix")
dir.create(destination, showWarnings = FALSE)

# 36b3.1  Use every complete row actually present in the local prefix ------
# The original stream was analyzed without saving the entire 29.5 GB file.
# One full member and part of the next survive. Never include a partial
# member in a comparison with a complete nucleus or in a pooled profile.
if (!full) {
    members <- read_pairs_prefix(archive_path)
    observed <- list()
    for (member in names(members)) {
        id <- sub("[.]contacts_unisex[.]pairs[.]gz$", "", member)
        index <- match(id, cells$id)
        if (is.na(index)) next
        complete <- members[[member]]$complete
        pairs <- pairs_table(members[[member]]$text, grid)
        print(head(pairs))
        profile <- score_dip_pairs(pairs, grid)
        discrepancy <- if (complete) max(abs(profile$color - published[index, ]), na.rm = TRUE) else NA_real_
        observed[[id]] <- cbind(data.table(id, complete, discrepancy), profile$depth)
        saveRDS(profile, file.path(destination, paste0(id, ".rds")))
    }
    summary <- rbindlist(observed)
    print(summary)
    write_precise(summary, file.path(destination, "depth.tsv"))
    cat("Saved available pairs with explicit completeness flags in", destination, "\n")
}

# 36b3.2  Conditional full replay from a local archive --------------------
# On a restored archive, stream one whole cell at a time. Pool only those
# passing S4. These counts are later contrasted with equal-cell means.
if (full) {
    stopifnot(digest::digest(file = archive_path, algo = "sha256") ==
                  "bb3faab1b0d77ddeb71ba43c24e518739f2421135c12ed8970146d4fda7c633f")
    totals <- setNames(vector("list", length(unique(cells$pool))), unique(cells$pool))
    colors <- matrix(NA_real_, nrow(cells), nrow(grid), dimnames = dimnames(published))
    depths <- list()
    files <- character()
    tarfile <- reticulate::import("tarfile", convert = FALSE)
    gzip <- reticulate::import("gzip", convert = FALSE)
    archive <- tarfile$open(archive_path, mode = "r|gz", bufsize = 1048576L)
    members <- reticulate::as_iterator(archive)
    repeat {
        item <- reticulate::iter_next(members)
        if (is.null(item)) break
        if (!reticulate::py_to_r(item$isfile())) next
        name <- basename(reticulate::py_to_r(item$name))
        id <- sub("[.]contacts_unisex[.]pairs[.]gz$", "", name)
        if (id %in% files) stop("Duplicate member ", id)
        files <- c(files, id)
        index <- match(id, cells$id)
        if (is.na(index)) next
        text <- reticulate::py_to_r(gzip$decompress(archive$extractfile(item)$read())$decode("utf-8"))
        pairs <- pairs_table(text, grid)
        profile <- score_dip_pairs(pairs, grid)
        colors[index, ] <- profile$color
        pool <- cells$pool[index]
        if (is.null(totals[[pool]])) totals[[pool]] <- integer(length(profile$packed))
        totals[[pool]] <- totals[[pool]] + profile$packed
        depths[[id]] <- cbind(data.table(id), profile$depth)
        if (length(depths) %% 100L == 0) cat(length(depths), id, nrow(pairs), "pairs\n")
    }
    archive$close()
    stopifnot(setequal(names(depths), cells$id))
    write_precise(data.table(id = files), file.path(destination, "members.tsv.gz"))
    write_precise(rbindlist(depths), file.path(destination, "depth.tsv"))
    saveRDS(colors, file.path(destination, "colors.rds"))
    for (pool in names(totals)) saveRDS(totals[[pool]], file.path(destination, paste0(pool, ".rds")))
    cat("Saved complete recalculated profiles and pooled counts in", destination, "\n")
}
