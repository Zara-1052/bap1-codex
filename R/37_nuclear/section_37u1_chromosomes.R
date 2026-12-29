# 37_nuclear/section_37u1_chromosomes.R
# Could one chromosome dominate the difference between activation rankings?
# Unit  a library outcome, recomputed after each autosome omission
# Inputs  37s2 fixed overlap weights, 37m1 eligibility and 41/42 measurements
# Outputs  37_nuclear/tables/history_chromosomes.tsv.gz and history_omissions.rds
# Working directory  research/R. Rscript 37_nuclear/section_37u1_chromosomes.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- subset(nuclear_tracks(), mark %in% history_marks)
pools <- dna_pools()
data <- matched_input(out, tracks, printed = TRUE)
weights <- readRDS(file.path(out, "history_weights.rds"))
chromosomes <- paste0("chr", 1:19)
sites <- data$sites[, .(chrom, source_index)]
code <- match(sites$chrom, chromosomes)
stopifnot(!anyNA(code), !anyDuplicated(sites))

# 37u1.1  Delete a whole chromosome, renormalizing remaining weights -------
# The original fit stays fixed. These are geography sensitivities, separate
# from the intervals across independently measured biological libraries.
without_chromosome <- function(y, w) {
    stopifnot(abs(sum(w) - 1) < 1e-8)
    mass <- rowsum(w, code)[, 1]
    sums <- rowsum(y * w, code)
    total <- colSums(sums)
    retained <- sweep(-sums, 2L, total, "+") / (1 - mass)
    result <- rbind(total, retained)
    rownames(result) <- c("none", chromosomes)
    result
}
contrast_by_age <- function(values, age, label, mutant) {
    cases <- age == label & mutant
    controls <- age == label & !mutant
    stopifnot(sum(cases) == sum(controls), any(cases))
    rowMeans(values[, cases, drop = FALSE]) - rowMeans(values[, controls, drop = FALSE])
}
groups <- unique(weights[, .(target, model)])
changes <- list()
for (i in seq_len(nrow(groups))) {
    current <- weights[groups[i], on = .(target, model)]
    stopifnot(!anyDuplicated(current, by = c("chrom", "source_index")))
    at <- current[sites, on = .(chrom, source_index)]
    a <- fifelse(is.na(at$w_high), 0, at$w_high)
    b <- fifelse(is.na(at$w_low), 0, at$w_low)
    high <- without_chromosome(data$signal, a)
    low <- without_chromosome(data$signal, b)
    protein <- log2(high / low)
    dna <- lapply(data$dna, function(m) without_chromosome(m, a) - without_chromosome(m, b))
    for (mark in c(unique(tracks$mark), names(dna))) {
        if (mark %in% names(dna)) {
            value <- dna[[mark]]
            ages <- pools$stage
            mutant <- pools$condition == "mutant"
        } else {
            use <- tracks$mark == mark
            value <- protein[, use, drop = FALSE]
            ages <- tracks$stage[use]
            mutant <- tracks$condition[use] == "mut"
        }
        adult <- contrast_by_age(value, ages, "adult", mutant)
        estimates <- list(adult = adult)
        if ("P12" %in% ages) {
            estimates$P12 <- contrast_by_age(value, ages, "P12", mutant)
            estimates$adult_minus_P12 <- adult - estimates$P12
        }
        for (stage in names(estimates)) {
            result <- estimates[[stage]]
            changes[[length(changes) + 1L]] <- data.table(target = groups$target[i], model = groups$model[i],
                    stage, mark, omitted = names(result), value = as.numeric(result))
        }
    }
}

# 37u1.2  Jackknife uncertainty retains the original all-chromosome center
# The 19 leave-one-out estimates are dependent. Apply the 18/19 factor.
omissions <- rbindlist(changes)
summary <- omissions[, {
    estimate <- value[omitted == "none"]
    rest <- value[omitted != "none"]
    stopifnot(length(estimate) == 1L, length(rest) == 19L)
    half <- qt(.975, 18L) * sqrt(18 / 19 * sum((rest - mean(rest))^2))
    .(value = estimate, lo = estimate - half, hi = estimate + half, drop_min = min(rest), drop_max = max(rest))
}, by = .(target, model, stage, mark)]
baseline <- fread(file.path(out, "history_matched.tsv.gz"))[method != "average_log"]
linked <- baseline[summary, on = .(target, model, stage, mark)]
stopifnot(nrow(linked) == nrow(summary), all(abs(linked$value - linked$delta) <= 5e-8))
print(summary[model == "all_measured" & stage == "adult" & mark %in% c("ac", "core_sum", "focal_hmc")])
saveRDS(omissions, file.path(out, "history_omissions.rds"))
write_precise(summary, file.path(out, "history_chromosomes.tsv.gz"))
cat("Saved", nrow(summary), "fixed-weight intervals in", out, "\n")
