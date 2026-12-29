# 36_architecture/section_36b4_dip_support.R
# Which deposited cells enter each contact pool and can we use all their scores?
# Unit  one S4 nucleus and its 1 Mb positions, then one contact pool
# Inputs  36a1, 36b1–2, complete stored unisex counts and cell scores
# Outputs  36_architecture/tables/{archive_members.tsv.gz,pair_checks.tsv.gz,
#          color_checks.tsv.gz,stream_progress.tsv,pool_totals.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36b4_dip_support.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("36_architecture/public_pool.R")
setDTthreads(1L)
out <- "36_architecture/tables"
work <- Sys.getenv("WORKROOT", "/data2/codex/work")
retained <- file.path(work, "retained/architecture")
rebuilt <- Sys.getenv("TAN_REBUILT_PAIRS") == "yes"
cells <- readRDS(file.path(out, "cells.rds"))
excluded <- fread(file.path(out, "excluded_cells.tsv.gz"))
published <- readRDS(file.path(out, "published.rds"))

# 36b4.1  Four bulk files explain the initial failed count check ----------
# The available bytes cannot enumerate the full archive a second time.
# Take only its filenames from the recorded inventory. Reconstruct both
# flags by matching to Table S4 and its quality filter.
if (rebuilt) {
    source_dir <- file.path(out, "pairs_complete")
    members <- fread(file.path(source_dir, "members.tsv.gz"))
    depth <- fread(file.path(source_dir, "depth.tsv"))
    calculated <- readRDS(file.path(source_dir, "colors.rds"))
} else {
    members <- fread("../investigations/architecture/results/archive_members.tsv.gz", select = "id")
    depth <- fread(file.path(retained, "stream_current.tsv"))
    original <- read_npz(file.path(retained, "calculated.npz"))
    calculated <- original$colors
    rownames(calculated) <- original$ids
}
stopifnot(!anyDuplicated(members$id), !anyDuplicated(depth$id), setequal(depth$id, cells$id),
          identical(rownames(calculated), cells$id), identical(dim(calculated), dim(published)))
setorder(members, id)
members[, `:=`(used = id %in% cells$id, in_s4 = id %in% c(cells$id, excluded$id))]
print(members[, .N, by = .(used, in_s4)])
print(members[in_s4 == FALSE])
stopifnot(all(cells$id %in% members$id))

# 36b4.2  Check the fraction of contacts spanning at least 10 Mb ----------
# Use autosomal cis pairs separated by at least 10 kb as the denominator.
# S4 total contacts and unisex counts are distinct measurements.
pair_checks <- cbind(depth, cells[match(depth$id, id), !"id"])
pair_checks[, ultra_diff := cis10m / cis10k - ultra]
print(summary(pair_checks[, .(unisex_minus_S4 = unisex - pairs, ultra_diff)]))

# 36b4.3  Compare equal-cell scores before forming any age profile ---------
# Published color2 values and the contact-derived means must agree on
# support as well as value. Reconstruct counts through the first 1,200
# nuclei in stream order, then through all 6,005.
color_checks <- rbindlist(lapply(seq_len(nrow(cells)), function(i) {
    a <- published[i, ]
    b <- calculated[i, ]
    error <- abs(a - b)
    data.table(cell = cells$id[i], n_published = sum(is.finite(a)), n_calculated = sum(is.finite(b)),
               max_error = max(error, na.rm = TRUE), n_miss = sum(is.finite(a) != is.finite(b)),
               n_bad = sum(error > 1e-12, na.rm = TRUE))
}))
progress <- rbindlist(lapply(c(seq(1200L, 6000L, by = 1200L), nrow(cells)), function(n) {
    d <- pair_checks[seq_len(n)]
    x <- color_checks[match(d$id, cell)]
    data.table(n, scores = sum(x$n_published), n_miss = sum(x$n_miss), n_bad = sum(x$n_bad),
          max_error = max(x$max_error), same = sum(x$max_error <= 1e-12),
          mean_abs_fraction = mean(abs(d$ultra_diff)), mean_depth_delta = mean(d$unisex - d$pairs))
}))
print(progress)

# 36b4.4  Count the diagonal once in the complete stored triangles --------
# This check constrains both the assignment to a pool and its total.
# It cannot independently verify every pixel in the absent pairs archive.
pools <- pair_checks[, .(cells = .N, unisex = sum(unisex)), by = pool]
pools[, in_triangle := vapply(pool, function(label) sum(tan_pool(label, work)), 0)]
print(pools[startsWith(pool, "B14") | startsWith(pool, "B56")])
stopifnot(all(pools$in_triangle == pools$unisex))
write_precise(members, file.path(out, "archive_members.tsv.gz"))
write_precise(pair_checks, file.path(out, "pair_checks.tsv.gz"))
write_precise(color_checks, file.path(out, "color_checks.tsv.gz"))
write_precise(progress, file.path(out, "stream_progress.tsv"))
write_precise(pools, file.path(out, "pool_totals.tsv"))
cat("Saved cell support and pooled contact checks in", out, "\n")
