# Rscript verification/contacts/enumerate_starts.R
# Independently check 31i and 31j. Enumerate individual legal starts in
# bounded chunks. At a given start, every width from the first hit through
# the end of the region is a hit. Difference arrays let us count all such
# widths at once, without iterating over every width at every start.
source("31_panels/panel_intervals.R")
folder <- "31_panels/tables"
old <- readRDS("31_panels/historical/sets.rds")
space <- list(pooled = old$pool, K27ac = merge_bed(old$consensus$K27ac))
targets <- old$loop_targets
eligible <- fread(file.path(folder, "acetylation_opportunities.tsv.gz"))
queries <- do.call(c, unname(old$queries[c("K27ac", "K27me3", "K119ub", "ATAC")]))
max_width <- max(vapply(queries, function(d) max(d$end - d$start), numeric(1)))
stopifnot(max_width <= 100000L)
scan_one <- function(footprint, targets) {
    counts <- matrix(0, nrow = max_width + 1L, ncol = length(targets) + 1L,
                     dimnames = list(NULL, c("all", names(targets))))
    # Each batch uses the actual interval endpoints. Enumerate every base.
    group <- ceiling(cumsum(footprint$end - footprint$start) / 1e6)
    for (part in unique(group)) {
        d <- footprint[group == part]
        n <- d$end - d$start
        pos <- sequence(n, from = d$start)
        longest <- pmin(rep(d$end, n) - pos, max_width)
        counts[1, 1] <- counts[1, 1] + length(pos)
        counts[, 1] <- counts[, 1] - tabulate(longest + 1L, max_width + 1L)
        for (name in names(targets)) {
            y <- targets[[name]]
            first <- findInterval(pos, y$end) + 1L
            shortest <- pmax(1L, c(y$start, Inf)[first] - pos + 1L)
            keep <- shortest <= longest
            counts[, name] <- counts[, name] + tabulate(shortest[keep], max_width + 1L) -
                                                tabulate(longest[keep] + 1L, max_width + 1L)
        }
    }
    cumulative <- apply(counts, 2L, cumsum)[seq_len(max_width), , drop = FALSE]
    stopifnot(all(cumulative >= 0), all(cumulative[, 1] >= cumulative[, -1, drop = FALSE]))
    cumulative
}
summary <- list()
for (s in names(space)) {
    totals <- list()
    for (ch in autosomes) {
        selected <- if (s == "pooled") targets else targets["loops_up"]
        x <- space[[s]][chrom == ch]
        y <- lapply(selected, function(d) d[chrom == ch])
        one <- scan_one(x, y)
        stopifnot(one[1L, 1L] == sum(x$end - x$start))
        totals[[ch]] <- one
        d <- eligible[chrom == ch]
        stopifnot(all(d[[paste0(s, "_chr_starts")]] == one[d$width, "all"]),
                  all(d[[paste0(s, "_chr_hits")]] == one[d$width, "loops_up"]))
        cat(s, ch, "checked", one[1, 1], "starts and", nrow(d), "query widths\n")
    }
    all <- Reduce("+", totals)
    stopifnot(all(eligible[[paste0(s, "_starts")]] == all[eligible$width, "all"]),
              all(eligible[[paste0(s, "_hits")]] == all[eligible$width, "loops_up"]))
    saveRDS(totals, file.path("verification/contacts", paste0("31j_", s, "_starts.rds")))
    if (s == "pooled") for (id in names(queries)) {
        q <- queries[[id]]
        d <- q[overlapsAny(as_ranges(q), as_ranges(space$pooled), type = "within")]
        w <- d$end - d$start
        for (tg in names(targets)) {
            expected <- sum(all[w, tg] / all[w, "all"])
            actual <- sum(hits(d, targets[[tg]]))
            summary[[paste(id, tg)]] <- data.table(query = id, target = tg, N = nrow(d), actual, expected,
                                                  log2OE = log2(actual / expected))
        }
    }
}
source("verification/contacts/compare.R")
verified <- rbindlist(summary)
fwrite(verified, "verification/contacts/31j_enumerated.tsv", sep = "\t")
write_comparisons(list(check_columns(verified, fread("../reviews/final/panel_spatial.tsv"),
    "direct starts by chromosome", c("query", "target"), exact = c("N", "actual"), tolerance = 1e-8)),
    "31j_direct.tsv")
