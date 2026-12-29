# 32_promoters/promoter_features.R
# Compare sequence-distance weighting with contact-informed weighting
# without changing the observations contributing to the two summaries.
source("32_promoters/promoter_profiles.R")
distance <- abs(contact_offsets)
bands <- list("20_50" = distance >= 4L & distance < 10L, "50_200" = distance >= 10L & distance < 40L,
              "200_1000" = distance >= 40L & distance <= 200L, "20_1000" = distance >= 4L)
offset <- .2
holdout <- c("chr2", "chr5", "chr10", "chr14", "chr19")
source_fields <- c("chrom","start","end","strand","tss","name","Ensembl_ID","length","gene_clean",
                   "adult_lfc","adult_mean","adult_se","adult_padj","P13_lfc","P13_mean","P13_se","P13_padj")
feature_files <- function(directory, age = "adult", method = "vc", width = 3L, variant = "reg") {
    file.path(directory, paste0("features_", age, "_", method, "_", width, "_", variant, ".rds"))
}
# Keep the elementary log transformation compatible with the source
# library. Some equal values are ranked explicitly by later models.
feature_log <- function(x, plus_one = FALSE) {
    np <- reticulate::import("numpy", convert = FALSE)
    value <- if (plus_one) array_from_file(np$log1p(np$array(x))) else array_from_file(np$log2(np$array(x)))
    direct <- if (plus_one) log1p(x) else log2(x)
    stopifnot(max(abs(value - direct)) < 1e-12)
    value
}
feature_log1p <- function(x) feature_log(x, TRUE)

# One row for each promoter, using local activity, gene span and chromatin.
# Keep missing PC1 as a separate indicator alongside the zero-filled values.
baseline_activity <- function(genes) {
    d <- list(local_length = feature_log(genes$length), local_close = feature_log1p(genes$adjacent_tss_count),
              local_shares = as.integer(genes$coding_tss_shared), local_ctcf = feature_log1p(genes$ctcf_n),
              local_k4 = feature_log1p(genes$k4me3_n), local_elements = feature_log1p(genes$local_n))
    names <- c(local_tss = "tss_", body = "", local_flank = "local_")
    for (mark in c("ac", "atac")) {
        for (label in names(names)) {
            scale <- if (label == "body") 1000 / genes$length else 1
            pc <- if (label == "body") .1 else .2
            control <- genes[[paste0(names[[label]], mark, "_wt")]] * scale
            mutant <- genes[[paste0(names[[label]], mark, "_ko")]] * scale
            d[[paste0(label, "_", mark)]] <- feature_log(control + pc)
            d[[paste0(label, "_d", mark)]] <- feature_log((mutant + pc) / (control + pc))
        }
    }
    windows <- c(body = "gene", local = "prom")
    for (loc in names(windows)) {
        for (mark in c("ATAC","H3K27ac","H2AK119ub","H3K27me3","Ring1B")) {
            for (field in c("ctrl","change","n")) {
                x <- genes[[paste("adult", windows[[loc]], mark, field, sep = "_")]]
                d[[paste(loc, mark, field, sep = "_")]] <- if (field == "n") feature_log1p(x) else x
            }
        }
    }
    d$domain_A <- fifelse(is.na(genes$adult_pc_wt), 0, genes$adult_pc_wt)
    d$domain_shift <- fifelse(is.na(genes$adult_pc_change), 0, genes$adult_pc_change)
    d$domain_missing <- as.integer(is.na(genes$adult_pc_wt))
    as.data.table(d)
}

# Pair a gene with the signed 5 kb neighbors of its TSS. Clipping allows
# a safe lookup at chromosome edges. Those entries all fail the contact mask.
neighboring_bins <- function(genes, bins) {
    stopifnot(all(bins$bin == seq_len(nrow(bins)) - 1L))
    positions <- outer(genes$tbin, contact_offsets, "+")
    positions[] <- pmax(0L, pmin(nrow(bins) - 1L, positions))
    lookup <- function(name) matrix(bins[[name]][positions + 1L], nrow(genes))
    source <- function(class) {
        fields <- paste(class, c("act_wt", "act_ko", "n"), sep = "_")
        list(wt = lookup(fields[1]), ko = lookup(fields[2]), n = lookup(fields[3]))
    }
    side <- outer(ifelse(genes$strand == "+", 1L, -1L), contact_offsets)
    quiet <- lookup("reg_n") == 0 & lookup("prom_n") == 0
    list(position = positions, reg = source("reg"), strict = source("strict"),
         intergenic = source("intergenic"), prom = source("prom"),
         quiet = list(quiet = quiet, up = quiet & side < 0, down = quiet & side > 0))
}
# Define location restrictions at bin resolution. For an extragenic
# neighbor require an additional gap of one complete bin outside the gene.
location_filter <- function(genes, positions, definition) {
    start <- positions * 5000L
    end <- start + 5000L
    left <- end <= genes$start - 5000L
    right <- start >= genes$end + 5000L
    plus <- genes$strand == "+"
    switch(definition,
        extragenic = left | right,
        intragenic = start >= genes$start & end <= genes$end,
        upstream = (left & plus) | (right & !plus),
        downstream = (right & plus) | (left & !plus),
        interior_distance = matrix(rep(distance >= 5L & distance <= 199L, each = nrow(genes)), nrow(genes)),
        matrix(TRUE, nrow(positions), ncol(positions)))
}

# The source used contiguous row sums, a float32 contact mean across six
# libraries and double dot products across distances. Keep the same
# arithmetic at ties. All weights and group definitions are supplied by R.
sum_neighbors <- function(x) {
    np <- reticulate::import("numpy", convert = FALSE)
    array_from_file(np$sum(np$ascontiguousarray(x), axis = 1L))
}
contact_totals <- function(weights, contact) {
    np <- reticulate::import("numpy", convert = FALSE)
    array_from_file(np$einsum("ij,ijk->ik", np$ascontiguousarray(weights), contact$observed))
}
contact_inputs <- function(scores) {
    np <- reticulate::import("numpy", convert = FALSE)
    valid <- is.finite(scores[, , 1L])
    stopifnot(!any(valid[, !pair_allowed]))
    scores[!is.finite(scores)] <- 0
    observed <- np$ascontiguousarray(scores, dtype = "float32")
    average <- array_from_file(np$mean(observed, axis = 2L))
    list(valid = valid, observed = observed, mean = average, maximum = apply(scores, 1L, max))
}

# Distance-only activity has weights 4 / absolute bin offset. Contact
# weighting multiplies by observed/expected at exactly the same positions.
# Return the extra information beyond the distance-only expectation.
candidate_features <- function(x, selected, contact, tag, regulatory) {
    np <- reticulate::import("numpy", convert = FALSE)
    usable <- selected & contact$valid
    w <- sweep(usable, 2L, 4 / pmax(1, distance), "*")
    abundance <- w * (x$wt + x$ko) / 2
    change <- w * (x$ko - x$wt)
    total <- sum_neighbors(abundance)
    linear_change <- sum_neighbors(change) / (total + offset)
    fields <- list(sum = feature_log1p(total), diff = linear_change, count = feature_log1p(rowSums(x$n * usable)),
                   abs = sum_neighbors(abs(change)) / (total + offset))
    if (regulatory) {
        signed <- (x$ko - x$wt) * usable
        fields$up <- pmax(apply(signed, 1L, max), 0)
        fields$down <- pmin(apply(signed, 1L, min), 0)
    }
    names(fields) <- paste("linear", tag, names(fields), sep = "_")
    if (regulatory) {
        weighted <- contact_totals(abundance, contact)
        target <- sum_neighbors(weighted) / 6
        numerator <- array_from_file(np$einsum("ij,ij->i", np$ascontiguousarray(change), np$ascontiguousarray(contact$mean)))
        fields[[paste0("pref_", tag, "_diff")]] <- numerator / (target + offset) - linear_change
        fields[[paste0("pref_", tag, "_strength")]] <- feature_log((target + offset) / (total + offset))
        mutant <- sum_neighbors(weighted[, 4:6]) / 3
        control <- sum_neighbors(weighted[, 1:3]) / 3
        fields[[paste0("dyn_", tag)]] <- (mutant - control) / (target + offset)
        if (endsWith(tag, "20_1000")) {
            for (j in 1:6) fields[[paste("rep", tag, contact_samples[j], sep = "_")]] <- weighted[, j] / (target + offset)
        }
    }
    as.data.table(fields)
}

# Noncandidate bins provide the corresponding background by strand.
background_features <- function(selected, contact, region, band) {
    w <- sweep(selected & contact$valid, 2L, 4 / pmax(1, distance), "*")
    weighted <- contact_totals(w, contact)
    target <- sum_neighbors(weighted) / 6
    control <- sum_neighbors(weighted[, 1:3]) / 3
    mutant <- sum_neighbors(weighted[, 4:6]) / 3
    fields <- list(mean = feature_log((target + offset) / (sum_neighbors(w) + offset)),
                   diff = (mutant - control) / (target + offset))
    names(fields) <- paste("background", region, band, names(fields), sep = "_")
    if (region == "quiet" && band == "20_1000") {
        for (j in 1:6) fields[[paste0("rep_quiet_", contact_samples[j])]] <- weighted[, j] / (target + offset)
    }
    as.data.table(fields)
}
