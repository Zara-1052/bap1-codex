# 36_architecture/section_36b2_partner_cpg.R
# Which megabases have measured contact-partner composition in each cell?
# Unit  a Tan scA/B value for one nucleus and one megabase
# Inputs  36a1 grid, 36b1 S4 cells and GSE246785 color2 archive identified in 37a
# Outputs  36_architecture/tables/{published.rds,published_support.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36b2_partner_cpg.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
archive_path <- file.path(root, "GSE246785_mouse.cpg_b1m.color2.tar.gz")
grid <- readRDS(file.path(out, "grid.rds"))
cells <- readRDS(file.path(out, "cells.rds"))
excluded <- fread(file.path(out, "excluded_cells.tsv.gz"))

# 36b2.1  Resolve every deposited center on the joint grid -----------------
# Decode the archive sequentially to avoid extracting thousands of files.
# The genomic lookup in R rejects repeated or unknown coordinates.
np <- reticulate::import("numpy", convert = FALSE)
read_cell <- function(text, name) {
    values <- fread(text = text, sep = "\t", header = FALSE, colClasses = c("character","integer","character"),
                    col.names = c("chrom","center","color"))
    # Read the printed decimal with the original binary64 decoder. At
    # a few positions the fast TSV reader rounds one bit differently.
    values[, color := array_from_file(np$array(color, dtype = "float64"))]
    i <- grid[values, on = .(chrom,center), which = TRUE]
    bad <- which(is.na(i) | duplicated(i))
    if (length(bad)) { print(values[bad[1L]]); stop("Missing or repeated bin for ", name) }
    row <- rep(NA_real_, nrow(grid))
    row[i] <- values$color
    row
}

# 36b2.2  Retain the original S4 row order and within-cell missingness ----
# score is a CG fraction among the sequence of a region's partners. A
# missing entry may reflect lack of qualifying contacts and stays missing.
tarfile <- reticulate::import("tarfile", convert = FALSE)
archive <- tarfile$open(archive_path, mode = "r|gz", bufsize = 1048576L)
members <- reticulate::as_iterator(archive)
colors <- matrix(NA_real_, nrow(cells), nrow(grid), dimnames = list(cells$id, grid$idx))
names_seen <- character()
repeat {
    item <- reticulate::iter_next(members)
    if (is.null(item)) break
    if (!reticulate::py_to_r(item$isfile())) next
    name <- sub("[.]cpg_b1m[.]color2$", "", basename(reticulate::py_to_r(item$name)))
    if (name %in% names_seen) stop("Repeated nucleus ", name)
    names_seen <- c(names_seen, name)
    i <- match(name, cells$id)
    if (is.na(i)) next
    text <- reticulate::py_to_r(archive$extractfile(item)$read()$decode("utf-8"))
    colors[i, ] <- read_cell(text, name)
    if (length(names_seen) %% 1000L == 1L) cat(length(names_seen), name, sum(is.finite(colors[i, ])), "bins\n")
}
archive$close()
stopifnot(setequal(names_seen, c(cells$id, excluded$id)))
support <- data.table(id = cells$id, autosomal = rowSums(is.finite(colors[, grid$aut])),
                      all = rowSums(is.finite(colors)))
print(summary(support$autosomal))
stopifnot(min(support$autosomal) > 0)
saveRDS(colors, file.path(out, "published.rds"))
write_precise(support, file.path(out, "published_support.tsv.gz"))
cat("Saved", nrow(colors), "nuclei by", ncol(colors), "windows in", out, "\n")
