# 30_loops/historical/section_30k_rank_and_width.R
# Which warnings affected the choice of a loop and which affected its comparison?
# Unit  an adult candidate or one label per complete resolution component,
#       then one adult loop class tested for excess gains or losses
# Inputs  30b candidates, 30e fits, 30i paired labels, 31g chromosome draws
# Outputs  30_loops/historical/{winner_order,missing_winners,matched_classes,
#          zero_class_draws}.tsv[.gz]
# Working directory  research/R
# Rscript 30_loops/historical/section_30k_rank_and_width.R

suppressPackageStartupMessages(library(data.table))
source("31_panels/overlap_measures.R")
source("shared/precision.R")
setDTthreads(1L)
input <- "30_loops/tables"
folder <- "30_loops/historical"
weights <- readRDS("31_panels/tables/chromosome_weights.rds")
rules <- c("finest", "historical", "singleton", "cluster")
categories <- c("enh_enh", "pro_enh", "pro_pro", "polycomb_polycomb", "both_CTCF")
changes <- c(up = "up_in_mutant", down = "down_in_mutant")
stopifnot(all(dim(weights) == c(10000, 19)), identical(colnames(weights), paste0("chr", 1:19)))

# 30k.1  Why did two sets of minimum adjusted P values disagree? -----------
# A test with several candidate positions has one historical winner. Ordering
# the winners by component first differs from retaining input order. The
# mismatch is visible even though one minimum is taken from each component.
d <- fread(file.path(input, "adult_candidates.tsv.gz"))
d[, best := min(old_q), by = cluster]
source_winners <- d[historical == TRUE]
component_winners <- source_winners[order(cluster)]
paired <- data.table(row = seq_len(nrow(source_winners)),
    input_component = source_winners$cluster, sorted_component = component_winners$cluster,
    input_min = source_winners$best, sorted_q = component_winners$old_q)
paired[, same_value := input_min == sorted_q]
print(paired[same_value == FALSE][1])
stopifnot(any(!paired$same_value), all(source_winners$best == source_winners$old_q))
# The next script version had already taken a copy before adding the
# finest label. Rebuild the selection from the fully annotated candidates.
before <- source_winners[, setdiff(names(source_winners), "finest"), with = FALSE]
stopifnot(!"finest" %in% names(before), !anyNA(component_winners$finest))
cat("Original winners at the finest position:", sum(component_winners$finest),
    "of", nrow(component_winners), "\n")
write_precise(paired, file.path(folder, "winner_order.tsv.gz"))

# 30k.2  Can every complete group be assigned an earlier resolution? ------
# Passing the all-candidate analysis does not ensure the previously chosen
# loop passed the laboratory filter. Keep both tests visible at these sites.
eligibility <- fread(file.path(input, "refit_eligibility.tsv.gz"))
missing <- list()
for (stage in c("adult", "P13")) {
    fit <- fread(file.path(input, paste0(stage, "_refits.tsv.gz")))
    all_rows <- fit[rule == "all"]
    complete <- all_rows[, .(valid = .N > 1L && .N == n[1L] && uniqueN(resolution) == .N), by = cluster]
    previous <- fit[rule == "historical", cluster]
    absent <- setdiff(complete[valid == TRUE, cluster], previous)
    excluded <- all_rows[cluster %in% absent,
        .(age, cluster, resolution, old_id, historical, old_q, PValue, FDR, logFC)]
    reasons <- eligibility[age == stage & rule == "historical",
        .(age, resolution, old_id, first_mask, second_mask, chosen, weak, tested)]
    missing[[stage]] <- merge(excluded, reasons, by = c("age", "resolution", "old_id"), all.x = TRUE)
    stopifnot(nrow(missing[[stage]]) == nrow(excluded), !anyNA(missing[[stage]]),
              !any(missing[[stage]]$tested))
    cat(stage, "components without the earlier test:", absent, "\n")
}
omitted <- rbindlist(missing)
print(omitted[historical == TRUE])
write_precise(omitted, file.path(folder, "missing_winners.tsv"))

# 30k.3  Can width matching yield zero observed hits in a resample? --------
# The first implementation silently discarded the matched statistic after
# computing it for each loop class. It used the left anchor's width. Both
# anchors have the same width. The released odds use all eligible loops.
pairs <- fread(file.path(input, "membership.tsv.gz"))[rule %in% rules]
stopifnot(all(pairs$end1 - pairs$start1 == pairs$end2 - pairs$start2))
width_check <- function(x, category, change) {
    selected <- x[[category]]
    hit <- x$direction == changes[[change]]
    left <- x[, .(chrom = chr1, start = start1, end = end1)]
    effects <- panel_effect(left, selected, hit, weights, match_width = TRUE)
    # Count zero draws directly. Only strata with both classes contribute.
    left[, stratum := width_decile(end - start), by = chrom]
    left[, yes := selected]
    left[, hit := hit]
    strata <- left[!is.na(stratum),
        .(query = sum(yes), comparison = sum(!yes),
          hits = sum(yes & hit), other_hits = sum(!yes & hit)),
        by = .(chrom, stratum)][query > 0 & comparison > 0]
    strata[, expected := query * other_hits / comparison]
    by_chr <- by_autosome(strata[, .(hits, expected)], strata$chrom)
    resampled <- weights %*% by_chr
    stopifnot(all(resampled[, "expected"] > 0))
    zero <- which(resampled[, "hits"] == 0)
    key <- if (category == "both_CTCF") "ctcf_ctcf" else category
    effects[, rule := x$rule[1L]]
    effects[, category := key]
    effects[, direction := change]
    effects[, n_zero := length(zero)]
    list(summary = effects, zero = data.table(rule = rep(x$rule[1L], length(zero)),
        category = rep(key, length(zero)), direction = rep(change, length(zero)),
        draw = zero, expected = resampled[zero, "expected"]))
}
example <- width_check(pairs[rule == "finest"], "enh_enh", "up")
print(example$summary)
comparisons <- list()
for (method in rules) {
    x <- pairs[rule == method]
    for (type in categories) for (sign in names(changes)) {
        comparisons[[paste(method, type, sign)]] <- width_check(x, type, sign)
    }
}
summary <- rbindlist(lapply(comparisons, "[[", "summary"))
zeros <- rbindlist(lapply(comparisons, "[[", "zero"))
print(summary[n_zero > 0, .(rule, category, direction, hits, matched_hits, n_zero, lo, hi)])
stopifnot(nrow(summary) == 40L, nrow(zeros) == sum(summary$n_zero),
          all(is.finite(summary$lo)), all(is.finite(summary$hi)))
write_precise(summary, file.path(folder, "matched_classes.tsv"))
write_precise(zeros, file.path(folder, "zero_class_draws.tsv"))
cat("Saved all 40 first-pass comparisons and", nrow(zeros), "zero draws in", folder, "\n")
