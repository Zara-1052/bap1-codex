# 33_compartments/section_33i1_early_chromatin.R
# Which local and neighboring chromatin features predate the adult PC1 shift?
# Unit  one clean 25 kb bin, regardless of switch status
# Inputs  33a PC1, control peak coverage, DiffBind aggregates and exact decisions
# Outputs  33_compartments/tables/{pc_predictors.rds,pc_cohorts.tsv.gz,pc_neighbors.tsv.gz}
# Working directory  research/R. Rscript 33_compartments/section_33i1_early_chromatin.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/promoter_features.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
full <- readRDS(file.path(out, "pc1_bins.rds"))
ticks <- fread(file.path(out, "exact_signs.tsv.gz"))
d <- full[clean == TRUE]
exact <- ticks[full$clean]
marks <- c(ub = "H2AK119ub", me3 = "H3K27me3", ac = "H3K27ac")
radii <- c(100000L, 500000L)
stopifnot(identical(d$chrom, exact$chrom), all(d$start == exact$start))

# 33i1.1  Separate current stage, genotype shift and context at each locus
# Zero-fill a fold only when the local count is also missing. The model
# retains peak number separately to distinguish these observations.
local <- d[, .(start_PC1 = P13_ctrl, start_gene = feature_log1p(ntss),
               earlyPC_shift = P13_change, end_PC1 = adult_ctrl)]
for (period in c("early", "late")) {
    age <- if (period == "early") "P12" else "adult"
    stage <- if (period == "early") "P13" else "adult"
    for (mark in names(marks)) {
        field <- paste(age, marks[mark], sep = "_")
        state <- paste0(period, "State_", mark)
        coverage <- d[[paste(stage, mark, "bp", sep = "_")]]
        n <- d[[paste0(field, "_n")]]
        control <- d[[paste0(field, "_ctrl")]]
        change <- d[[paste0(field, "_fold")]]
        stopifnot(identical(is.na(n), is.na(control)), identical(is.na(n), is.na(change)))
        local[[paste0(state, "bp")]] <- feature_log1p(coverage / 1000)
        local[[paste0(state, "n")]] <- feature_log1p(fcoalesce(n, 0L))
        local[[paste0(state, "ctrl")]] <- fcoalesce(control, 0)
        local[[paste0(period, "Delta_", mark)]] <- fcoalesce(change, 0)
    }
}
print(cbind(d[1:3, .(chrom, start, P12_H3K27me3_fold, P12_H3K27me3_n)], local[1:3, .(earlyState_me3n, earlyDelta_me3)]))

# 33i1.2  Exclude the focal bin from each within-chromosome neighborhood
# Eligible starts can be irregularly spaced after masking. Compute the
# two bounds from base-pair positions. Each available neighbor counts once.
neighbors <- function(d, measurements, radius) {
    values <- as.matrix(measurements)
    output <- matrix(0, nrow(d), ncol(values))
    number <- integer(nrow(d))
    for (ch in unique(d$chrom)) {
        i <- which(d$chrom == ch)
        start <- d$start[i]
        stopifnot(all(diff(start) > 0))
        left <- findInterval(start - radius, start, left.open = TRUE)
        right <- findInterval(start + radius, start)
        n <- right - left - 1L
        stopifnot(all(n >= 0))
        number[i] <- n
        x <- values[i, , drop = FALSE]
        # Sequential double-precision sums match the historical tie order.
        prefix <- matrix(0, nrow(x) + 1L, ncol(x))
        for (j in seq_len(nrow(x))) prefix[j + 1L, ] <- prefix[j, ] + x[j, ]
        total <- prefix[right + 1L, ] - prefix[left + 1L, ] - x
        answer <- total / pmax(1L, n)
        answer[n == 0, ] <- 0
        output[i, ] <- answer
    }
    colnames(output) <- paste0(sub("_", "Near_", names(measurements)), "_", radius %/% 1000L, "kb")
    list(number = number, values = as.data.table(output))
}
near <- neighbors(d, local, radii[1])
far <- neighbors(d, local, radii[2])
features <- cbind(local, near$values, far$values)
stopifnot(all(is.finite(as.matrix(features))))
write_precise(d[, .(chrom, start, end, neighbors_100kb = near$number, neighbors_500kb = far$number)],
              file.path(out, "pc_neighbors.tsv.gz"))

# 33i1.3  The early-only population avoids an adult selection criterion ----
# Check every binary decision using exact sums in thousandths. The pooled
# selector here averages the two genotype means, unlike 33e1's six-term sum.
labels <- d[, .(chrom, start, end, b100, P13_ctrl, P13_mut, P13_change, adult_ctrl,
             adult_mut, adult_change, did, higher = held, in_A)]
labels[, switch := d$both & d$flip]
labels[, pooled := d$both & P13_ctrl + P13_mut > 0 & adult_ctrl + adult_mut < 0]
labels[, early := d$P13_me3_bp > 0 & P13_ctrl > 0]
labels[, switch_ticks := d$both & exact$flip]
labels[, pooled_ticks := d$both & exact$early + exact$early_mut > 0 & exact$adult + exact$adult_mut < 0]
labels[, early_ticks := d$P13_me3_bp > 0 & exact$early > 0]
labels[, `:=`(higher_ticks = exact$held, in_A_ticks = exact$in_A)]
for (field in c("switch", "pooled", "early", "higher", "in_A")) {
    exact_field <- labels[[paste0(field, "_ticks")]]
    cat(field, sum(labels[[field]]), "original,", sum(labels[[field]] != exact_field), "threshold differences\n")
}
write_precise(labels, file.path(out, "pc_cohorts.tsv.gz"))
saveRDS(list(features = features, labels = labels), file.path(out, "pc_predictors.rds"))
cat("Saved", ncol(features), "predictors per bin and three PC1 populations in", out, "\n")
