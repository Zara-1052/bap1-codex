# 37_nuclear/section_37u2_separate_replicates.R
# Can rankings from one P7/P60 pair predict activity in the other two libraries?
# Unit  one site, a pair used for ranking and its two held-out normal measurements
# Inputs  37r1 scores and 37s1 profiles at historical precision, 41/42 lab data
# Outputs  37_nuclear/tables/history_repeated{.tsv.gz,_balance.tsv,_weights.rds}
# Working directory  research/R. Rscript 37_nuclear/section_37u2_separate_replicates.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- subset(nuclear_tracks(), mark %in% history_marks)
pools <- dna_pools()
lab <- matched_input(out, tracks, printed = TRUE)
ranks <- c(Frank = "Zhao", Zhao = "Frank")
pairs <- data.table(rank_P7 = c(1L, 1L, 2L, 2L), rank_P60 = c(1L, 2L, 1L, 2L))
library_rows <- comparisons <- weight_rows <- list()
for (i in seq_len(nrow(pairs))) {
    p7 <- pairs$rank_P7[i]
    p60 <- pairs$rank_P60[i]
    x <- copy(lab$sites)
    # 37u2.1  Use exactly one normal replicate per age for the rank --------
    # The other pair supplies a separate diagnostic of residual imbalance.
    early <- x[[paste0("P7_", p7)]] + .1
    late <- x[[paste0("P60_", p60)]] + .1
    x[, Frank := history_log2(late / early)]
    x[, c("raw7", "raw60") := .(history_log2(early), history_log2(late))]
    x[, Frank_strength := (raw7 + raw60) / 2]
    x[, held_Frank := history_log2((x[[paste0("P60_", 3 - p60)]] + .1) / (x[[paste0("P7_", 3 - p7)]] + .1))]

    for (target in names(ranks)) {
        assignment <- conditional_tails(x, target, ranks[[target]])
        selected <- which(assignment != 0L)
        high <- assignment[selected] == 1L
        d <- x[selected]
        protein <- lab$signal[selected, , drop = FALSE]
        dna <- lapply(lab$dna, function(m) m[selected, , drop = FALSE])
        for (name in c("raw", "all_measured")) {
            fit <- history_weights(d, high, history_terms(target)[[name]])
            a <- fit$a
            b <- fit$b
            info <- data.table(rank_P7 = p7, rank_P60 = p60, target, model = name,
                     high = sum(high), low = sum(!high), ess_high = 1 / sum(a^2), ess_low = 1 / sum(b^2))
            key <- paste(i, target, name)
            weight_rows[[key]] <- data.table(source_index = d$source_index, rank_P7 = p7, rank_P60 = p60,
                                         target, model = name, weight_high = a, weight_low = b)
            markers <- c("Frank", "Zhao", "held_Frank", "P63_mature", "P14_mature", "P07_mature")
            comparisons[[key]] <- rbindlist(lapply(markers, function(mark) {
                y <- d[[mark]]
                cbind(info, data.table(mark, diff = sum((a - b) * y), high_avg = sum(a * y), low_avg = sum(b * y)))
            }))
            library_rows[[key]] <- cbind(history_libraries(a, b, protein, dna, tracks, pools), info)
        }
    }
}

# 37u2.2  Summarize the reused reference splits without treating them as
# additional replicates. The model still tests the original Bap1 libraries.
estimates <- library_tests(rbindlist(library_rows), tracks, pools, names(info), by_batch = FALSE)
setnames(estimates, "age", "stage")
reported <- estimates[mark %in% c("ac", "ub", "atac", "core_sum", "focal_hmc")]
balance <- rbindlist(comparisons)
print(balance[mark %in% c("Frank", "Zhao", "held_Frank"),
              .(mean = mean(diff), minimum = min(diff), maximum = max(diff)), by = .(target, model, mark)])
write_precise(reported, file.path(out, "history_repeated.tsv.gz"))
write_precise(balance, file.path(out, "history_repeated_balance.tsv"))
saveRDS(rbindlist(weight_rows), file.path(out, "history_repeated_weights.rds"))
cat("Saved all four held-normal-replicate comparisons in", out, "\n")
