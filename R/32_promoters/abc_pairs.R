# 32_promoters/abc_pairs.R
# Recovery of measurements missing from a selected ABC enhancer-gene pair.
source("shared/decimal_input.R")
pair_key <- c("chr", "start", "end", "TargetGene")
pair_fields <- c("ABC.Score", "ABC.Score.Numerator", "activity_base", "hic_contact_pl_scaled_adj", "hic_contact")
score_names <- c("dA", "dC", "dAC", "dABC", "contact_weighted_dA", "activity_weighted_dC",
                 "linear_dA", "reference_dA")

# Recover each excluded gene's actual measurements from its companion
# prediction file. Restrict by the complete pair key and original distance
# before retaining a record. The chunk reader only decodes the input.
missing_measurements <- function(file, omitted) {
    join <- c(pair_key, "distance")
    fields <- c(join, pair_fields, "TargetGeneIsExpressed", "isSelfPromoter")
    target <- unique(omitted$TargetGene)
    pd <- reticulate::import("pandas", convert = FALSE)
    stream <- pd$read_csv(file, sep = "\t", usecols = as.list(fields), chunksize = 80000L)
    on.exit(stream$close())
    pieces <- reticulate::iterate(stream, function(part) {
        v <- as.data.table(reticulate::py_to_r(part))
        use <- v[TargetGene %chin% target]
        stopifnot(!any(use$TargetGeneIsExpressed))
        use[omitted, on = join, nomatch = 0L]
    }, simplify = FALSE)
    x <- rbindlist(pieces)
    stopifnot(!anyDuplicated(x, by = join), !any(x$isSelfPromoter), all(x$hic_contact_pl_scaled_adj > 0))
    missing <- omitted[!x, on = join]
    if (nrow(missing)) { print(missing[1]); stop("No excluded-gene measurement") }
    stopifnot(!anyNA(x[, ..pair_fields]))
    x[order(index_row)]
}

# Restore both genotype panels for exactly the supplied set of pairs.
# Retain the original flags separately when using a recovered table.
# The index column of an earlier export can be stale for a subset. Join
# on the full key instead. A stored zero is required before replacement.
restore_abc_pairs <- function(source, restored) {
    result <- copy(source)
    stopifnot(!anyDuplicated(result, by = pair_key), !anyDuplicated(restored, by = pair_key))
    result[, restored_genotype := "neither"]
    for (genotype in c("WT","KO")) {
        chosen <- restored[reinstated_condition == genotype]
        i <- result[chosen, on = pair_key, which = TRUE]
        present <- which(!is.na(i))
        fields <- paste0(pair_fields, "_", genotype)
        stopifnot(all(as.matrix(result[i[present], ..fields]) == 0))
        result[i[present], (fields) := chosen[present, pair_fields, with = FALSE]]
        result[i[present], restored_genotype := genotype]
        stopifnot(all(result[[paste0("hic_contact_pl_scaled_adj_", genotype)]] > 0))
    }
    result[, hic_data_wt := hic_contact_WT > 0]
    result[, hic_data_ko := hic_contact_KO > 0]
    result[, has_hic_either := hic_data_wt | hic_data_ko]
    # Preserve decisions at a strict 0.01 threshold by subtracting and
    # rounding to the original six decimal places.
    result[, delta_ABC := round(ABC.Score_KO - ABC.Score_WT, 6L)]
    result[, delta_unnorm := round(ABC.Score.Numerator_KO - ABC.Score.Numerator_WT, 6L)]
    result
}

# The product shift equals the sum of two symmetric terms. The six-place
# input means a small residual is expected after multiplication.
abc_components <- function(table) {
    x <- copy(table)
    x[, dA := activity_base_KO - activity_base_WT]
    x[, dC := hic_contact_pl_scaled_adj_KO - hic_contact_pl_scaled_adj_WT]
    x[, dAC := ABC.Score.Numerator_KO - ABC.Score.Numerator_WT]
    x[, dABC := ABC.Score_KO - ABC.Score_WT]
    x[, contact_weighted_dA := dA * (hic_contact_pl_scaled_adj_WT + hic_contact_pl_scaled_adj_KO) / 2]
    x[, activity_weighted_dC := dC * (activity_base_WT + activity_base_KO) / 2]
    x[, linear_dA := dA * 5000 / pmax(distance, 5000)]
    x[, reference_dA := dA / (pmax(distance, 5000) + 1)^.87]
    discrepancy <- abs(x$dAC - x$contact_weighted_dA - x$activity_weighted_dC)
    cat("Largest discrepancy from product decomposition", max(discrepancy), "\n")
    stopifnot(all(discrepancy < .0001))
    x
}
