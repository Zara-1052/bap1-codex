# 37_nuclear/normal_history.R
# Normal chromatin histories at the same regulatory sites and P14 deciles.
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/timing_comparisons.R")
history_marks <- c("ac", "ub", "me3", "atac", "k36me2", "ring")
histories <- c("Zhao", "Frank", "Laas")
normal_versions <- c("dedup75", "dedup0", "dedup125", "q75", "all75")

# Normalize a single whole-cerebellum library before any replicate
# averaging. The denominators count retained autosomal read endpoints.
normal_counts <- function(out, sites, label) {
    data <- fread(file.path(out, "frank_valid_reads.tsv"))
    sources <- fread(file.path(out, "frank_realignments.tsv"))
    data <- merge(data, sources[, .(accession, age, rep, sha256)], by = "accession", all = TRUE)
    stopifnot(nrow(data) == 4L, !anyDuplicated(data$accession), all(data$sha256 == data$source))
    lib <- list()
    for (i in seq_len(nrow(data))) {
        id <- data$accession[i]
        path <- file.path(out, "frank_reads", paste0(id, "_counts.rds"))
        stopifnot(data$output[i] == digest::digest(file = path, algo = "sha256"))
        all <- readRDS(path)
        q <- all[panel == label]
        stopifnot(!anyDuplicated(q$source_index))
        index <- match(sites$source_index, q$source_index)
        observed <- q[index]
        stopifnot(all(observed$chrom == sites$chrom), all(observed$center == sites$center),
                  all(observed$end - observed$start == 1001L))
        for (mode in normal_versions) {
            name <- paste(data$age[i], data$rep[i], mode, sep = "_")
            lib[[name]] <- 1e6 * observed[[mode]] / data[[mode]][i]
        }
    }
    as.data.table(lib)
}

# Within each P14 decile, ties receive their average rank. Conditional
# deciles use the integer part of ten times the fractional rank, capped
# at nine, whereas the original P14 decile used quantile boundaries.
rank_portion <- function(value, stratum) {
    rank <- data.table(value, stratum)
    rank[, portion := base::rank(value, ties.method = "average") / .N, by = stratum]
    stopifnot(!anyNA(rank$portion))
    rank$portion
}
history_tails <- function(value, stratum) {
    portion <- rank_portion(value, stratum)
    fifelse(portion > .8, 1L, fifelse(portion <= .2, -1L, 0L))
}
conditional_tails <- function(sites, ranking, condition) {
    fraction <- rank_portion(sites[[condition]], sites$mid_bin)
    strata <- sites$mid_bin * 10L + pmin(9L, as.integer(fraction * 10))
    history_tails(sites[[ranking]], strata)
}

# Main quintiles, concordant and discordant extremes, and conditional
# rankings. The last comparison at Frank sites uses binary peak calls.
history_assignments <- function(d) {
    tests <- list()
    source <- c(histories, "Laas_IP", "Laas_input", "Frank_rep1", "Frank_rep2", "Frank_pc05", "Frank_pc25",
                "Frank_dedup0", "Frank_dedup125", "Frank_q75", "Frank_all75")
    tails <- setNames(lapply(source, function(key) history_tails(d[[key]], d$mid_bin)), source)
    register <- function(reference, rule, value) list(reference = reference, rule = rule, value = value)
    for (key in source) tests[[key]] <- register(key, "quintiles", tails[[key]])
    for (pair in combn(histories, 2L, simplify = FALSE)) {
        first <- tails[[pair[1]]]
        second <- tails[[pair[2]]]
        different <- paste(pair, collapse = "_vs_")
        same <- paste(pair, collapse = "_and_")
        tests[[different]] <- register(different, "discordant", fifelse(first == -second, first, 0L))
        tests[[same]] <- register(same, "concordant", fifelse(first == second, first, 0L))
    }
    for (target in histories) {
        for (condition in c(setdiff(histories, target), paste0(target, "_strength"))) {
            rule <- paste0("given_", condition)
            tests[[paste(target, rule)]] <- register(target, rule, conditional_tails(d, target, condition))
        }
    }
    if ("detected" %in% names(d)) {
        tests$original <- register("original", "detection",
                                  fifelse(d$detected == "Late", 1L, fifelse(d$detected == "Early", -1L, 0L)))
    }
    tests
}

# The normal-history analysis used a narrower mark set. DNA labels are
# converted to the chromatin convention only after establishing pool order.
history_library_labels <- function(values, pools) {
    values[, label := fifelse(method == "mean", "evoC", "chromatin")]
    values[method == "mean", condition := fifelse(condition == "mutant", "mut", "ctrl")]
    strata <- paste(pools$sex, pools$batch, sep = "_")
    values[method == "mean", batch := strata[match(track, pools$sample_id)]]
    values
}
