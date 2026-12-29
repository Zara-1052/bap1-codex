# 37_nuclear/section_37r1_activation_scores.R
# Does activating over the whole P7–P60 window identify the same sites as P10–P20?
# Unit  a DNA-supported regulatory site with three independent normal measurements
# Inputs  37m1 groups, 37q2 Frank counts, 47c Laas IP and input measurements
# Outputs  37_nuclear/tables/normal_{lineage,frank}_scores.tsv.gz and normal_correlations.tsv.gz
# Working directory  research/R. Rscript 37_nuclear/section_37r1_activation_scores.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("shared/decimal_input.R")
source("37_nuclear/normal_history.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
independent <- as.data.table(tsv_decimal("47_progression/tables/independent_measurements.tsv.gz"))
correlations <- list()
for (label in c("lineage", "frank")) {
    # 37r1.1  Match exact source rows, chromosome and both coordinates -------
    sites <- fixed_timing(label, out, tracks)$sites
    chip <- normal_counts(out, sites, label)
    third <- independent[panel == label]
    stopifnot(!anyDuplicated(third$id))
    j <- match(paste0(label, "_", sites$source_index), third$id)
    comparison <- third[j]
    stopifnot(!anyNA(j), all(comparison$chrom == sites$chrom), all(comparison$start == sites$start),
              all(comparison$end == sites$end), all(is.finite(as.matrix(comparison[, .(P7_IP, P21_IP, P7_input, P21_input)]))),
              all(abs(comparison$P20_IP - sites$d14) <= 1e-5 + 1e-5 * abs(sites$d14)))

    # 37r1.2  Retain each study's own unit and offset ----------------------
    # Use the log ratio here, and compare ranks directly with 37m1, which
    # subtracted the corresponding logs. The Laas score subtracts input.
    scores <- sites[, .(chrom, center, source_index, d4, d8, d14, mid_bin, time_group)]
    scores[, Zhao := log2((d14 + .05) / (d4 + .05))]
    scores[, Laas_IP := log2((comparison$P21_IP + .01) / (comparison$P7_IP + .01))]
    scores[, Laas_input := log2((comparison$P21_input + .01) / (comparison$P7_input + .01))]
    scores[, Laas := Laas_IP - Laas_input]
    scores[, Laas_strength := log2((comparison$P21_IP + .01) * (comparison$P7_IP + .01)) / 2]
    scores[, Zhao_strength := log2((d14 + .05) * (d4 + .05)) / 2]
    for (mode in normal_versions) {
        late <- (chip[[paste0("P60_1_", mode)]] + chip[[paste0("P60_2_", mode)]]) / 2
        early <- (chip[[paste0("P7_1_", mode)]] + chip[[paste0("P7_2_", mode)]]) / 2
        change <- log2((late + .10) / (early + .10))
        if (mode == "dedup75") {
            scores[, c("Frank", "Frank_P60", "Frank_P7") := .(change, late, early)]
            scores[, Frank_strength := log2((late + .1) * (early + .1)) / 2]
            scores[, Frank_pc05 := log2((late + .05) / (early + .05))]
            scores[, Frank_pc25 := log2((late + .25) / (early + .25))]
            for (rep in 1:2) {
                p60 <- chip[[paste0("P60_", rep, "_", mode)]]
                p7 <- chip[[paste0("P7_", rep, "_", mode)]]
                fields <- paste0(c("Frank_rep", "P60_", "P7_"), rep)
                scores[, (fields) := .(log2((p60 + .1) / (p7 + .1)), p60, p7)]
            }
        } else scores[, (paste0("Frank_", mode)) := change]
    }
    if (label == "frank") scores[, detected := sites$ac_frank]

    # 37r1.3  Compare the rankings before and after filtering on P14 signal
    fields <- c(histories, "d8", "Frank_rep1", "Frank_rep2", "P7_1", "P7_2", "P60_1", "P60_2", "Laas_input", "Frank_strength")
    for (region in c("all", "mid_active")) {
        d <- if (region == "all") scores else scores[d8 >= .15]
        pairs <- combn(fields, 2L, simplify = FALSE)
        ranks <- cor(as.matrix(d[, ..fields]), method = "spearman")
        correlations[[paste(label, region)]] <- rbindlist(lapply(pairs, function(pair) {
            data.table(panel = label, region, n = nrow(d), first = pair[1], second = pair[2], rho = ranks[pair[1], pair[2]])
        }))
        if (label == "frank") print(d[, lapply(.SD, median), by = detected, .SDcols = c(histories, "Frank_rep1", "Frank_rep2")])
    }
    print(scores[d8 >= .15, .(n = .N, rho = cor(Frank, Zhao, method = "spearman"))])
    saveRDS(scores, file.path(out, paste0("normal_", label, "_all.rds")))
    write_precise(scores[d8 >= .15], file.path(out, paste0("normal_", label, "_scores.tsv.gz")))
    write_precise(scores[d8 >= .15], file.path(out, paste0("normal_", label, "_scores_10g.tsv.gz")), digits = 10L)
}
write_precise(rbindlist(correlations), file.path(out, "normal_correlations.tsv.gz"))
cat("Saved three-study activation scores and all rank comparisons in", out, "\n")
