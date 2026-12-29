# Rscript verification/contacts/check_31j.R
# Confirm every peak, placement opportunity and count. The analytic estimates
# use up to 16,412 summed probabilities. Use 1e-8 on sums, within the original
# audit criterion and the eight-decimal precision of the paper-specific log.
source("verification/contacts/compare.R")
source("31_panels/spatial.R")
source("31_panels/historical/prefix_sampler.R")
folder <- "31_panels/tables"
prior <- "../reviews/paper_null_critique"
coordinates <- c("chrom", "start", "end")
checks <- list()
for (set in c("acetylation_queries.tsv.gz", "acetylation_opportunities.tsv.gz", "acetylation_counts.tsv",
              "query_support.tsv", "acetylation_parents.tsv", "parent_labels.tsv", "same_support.tsv",
              "acetylation_space.tsv")) {
    original <- if (set == "query_support.tsv") "members.tsv" else set
    ref <- fread(file.path(prior, original))
    x <- fread(file.path(folder, set))
    keys <- switch(set, acetylation_counts.tsv = "source", query_support.tsv = "query",
        acetylation_space.tsv = "pool", if ("target" %in% names(ref)) c("query", "target") else coordinates)
    count_fields <- grep("(_n$|^n$|hits|_bp$|^bp_|query_only|_exact|_overlap|_starts|_count|_universe|^.*_hit$|^universe$|^n_)", names(ref), value = TRUE)
    checks[[set]] <- check_columns(x, ref, set, keys, tolerance = if (grepl("space|labels|support", set)) 1e-8 else 0,
                                   exact = count_fields)
}
lines <- readLines("../logs/paper_spot_check.log")
rows <- grep("condition_on_chromosome=", lines, value = TRUE)
parts <- do.call(rbind, strsplit(gsub("[[:alnum:]_]+=", "", rows), " "))
bounds <- do.call(rbind, strsplit(parts[, 6], "-", fixed = TRUE))
prior_counts <- data.table(model = parts[, 1], same_chromosome = as.logical(parts[, 2]),
    n = as.integer(parts[, 3]), hits = as.integer(parts[, 4]), expected = as.numeric(parts[, 5]),
    lower = as.integer(bounds[, 1]), upper = as.integer(bounds[, 2]))
checks[["distribution"]] <- check_columns(fread(file.path(folder, "acetylation_distribution.tsv")),
    prior_counts, "exact model count ranges", c("model", "same_chromosome"), exact = c("n","hits","lower","upper"),
    tolerance = 1e-8)
# The separate paper check uses numeric chromosome order and gained loops.
# Its permutation sequence differs from the original lexical test in 31i2.
old <- readRDS("31_panels/historical/sets.rds")
mask <- readRDS(file.path(folder, "panel_regions.rds"))$mask
pool <- old$pool
target <- old$loop_targets$loops_up
gains <- old$queries$K27ac$K27ac_up
gains <- gains[order(match(chrom, autosomes), start, end)]
idx <- prefix_index(pool)
w <- gains$end - gains$start
set.seed(42L)
observed <- replicate(12, {
    left <- draw_prefix(idx, w)
    chr <- floor(left / 2e8)
    local <- left - 2e8 * chr
    z <- data.table(chrom = autosomes[chr + 1L], start = local, end = local + w)
    c(total = nrow(z), whole = sum(overlapsAny(as_ranges(z), as_ranges(pool), type = "within")),
      touch = sum(hits(z, pool)), masked = sum(hits(z, mask)), hits = sum(hits(z, target)))
})
reference <- rbindlist(lapply(rownames(observed), function(key) {
    row <- grep(paste0("^", key, " +[0-9]"), lines, value = TRUE)
    stopifnot(length(row) == 1L)
    as.data.table(as.list(scan(text = sub("^[a-z]+", "", row), quiet = TRUE)))
}))
checks[["numeric order"]] <- check_columns(as.data.table(observed), reference, "12 spot-check simulations")
write_comparisons(checks, "31j_fixed_queries.tsv")
