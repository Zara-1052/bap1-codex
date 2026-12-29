# 36_architecture/section_36h3_development_ratios.R
# Do the matched groups retain the same fraction of normal differentiation?
# Unit  a gain minus loss difference in one library or one matched chromosome
# Inputs  36h2 matched samples and per-pair means, 36e2 laboratory identities
# Outputs  36_architecture/tables/{development_ratios.tsv,development_gaps.tsv,
#          arms.tsv,label_permutations.tsv,development_draws.rds}
# Working directory  research/R. Rscript 36_architecture/section_36h3_development_ratios.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/contrast_statistics.R")
source("36_architecture/retention.R")
setDTthreads(1L)
out <- "36_architecture/tables"
measurements <- readRDS(file.path(out, "matched.rds"))
pairs <- after_export(measurements$pairs)
samples <- after_export(measurements$samples)
metadata <- readRDS(file.path(out, "omics.rds"))$metadata
dna <- c("hmc","mc","fraction","total")
assays <- c("pc","transAB","raw_color","u10_near","u10_trans","trans_near","share",dna)
forms <- c("mid","early","late")

# 36h3.1  Define exchangeable units before examining their effects --------
# The four DNA control and mutant libraries within each age share the
# same pattern of strata. The earlier libraries are grouped by sex and
# the later libraries by sex and batch. Hi-C has no such pairing here.
h <- metadata[mark == "hmc"]
print(h[, .(track, stage, sex, batch, condition)])
strata <- list(P12 = h[stage == "P12", sex], adult = h[stage == "adult", paste(sex, batch)])
for (key in names(strata)) {
    stopifnot(identical(strata[[key]][1:4], strata[[key]][5:8]))
}
choices <- list(P12 = label_choices(strata$P12), adult = label_choices(strata$adult),
                HiC = label_choices(rep(1, 6)))
print(vapply(choices, nrow, 1L))

# 36h3.2  Compare ratios without assuming shared animals across assays ----
# A ratio can be unstable near a zero control change. Retain the sign
# reversal rate of the bootstrap denominator, especially for the sum.
ratio <- labels <- arms <- gaps <- chromosome_draw <- list()
for (form in forms) {
    selected <- which(pairs$form == form)
    panel <- pairs[selected]
    draws <- chromosome_draws(panel$chrom, 5000L, 4561L)
    weights <- draws[, match(panel$chrom, colnames(draws)), drop = FALSE]
    weights <- weights / rowSums(weights)
    by_mark <- list()
    for (name in assays) {
        matched <- samples[match == form & assay == name & mode == "value"]
        y <- matched$diff
        if (name %in% dna) {
            stopifnot(identical(matched$track, metadata[mark == name, track]))
            permutation <- assignment_test(y, choices$P12, choices$adult)
        } else {
            permutation <- assignment_test(y, choices$HiC, choices$HiC)
        }
        key <- data.table(match = form, assay = name)
        labels[[length(labels) + 1L]] <- cbind(key, permutation)
        read_arm <- function(arm) {
            fields <- paste(name, arm, 0:3, sep = "_")
            as.matrix(panel[, ..fields])
        }
        gain <- read_arm("gain")
        loss <- read_arm("loss")
        difference <- gain - loss
        means <- vapply(split(y, rep(1:4, each = length(y)/4)), mean, 0)
        stopifnot(max(abs(means - colMeans(difference))) < 2e-6)
        boot <- (weights %*% difference) %*% t(four_groups)
        control <- boot[, "controlAge"]
        r <- boot[, "mutAge"] / control
        by_mark[[name]] <- r
        limits <- quantile(r, c(.025,.975), names = FALSE)
        ratio[[length(ratio) + 1L]] <- cbind(key, development_ratio(y), chr_lo = limits[1L],
               chr_hi = limits[2L], sign_change = mean(sign(control) != sign(mean(control))))

        # 36h3.3  Return to the two arms separately -----------------------
        # An overall deficit can arise mostly from a smaller rise in
        # normal gains or a greater rise in normal losses.
        for (arm in c("gain","loss","diff")) {
            matrix <- switch(arm, gain = gain, loss = loss, diff = difference)
            values <- matched[[arm]]
            comparisons <- library_intervals(split(values, rep(1:4, each = length(values)/4)))
            comparisons[, contrast := early_label(contrast)]
            intervals <- apply((weights %*% matrix) %*% t(four_groups), 2L, quantile, c(.025,.975), names = FALSE)
            arms[[length(arms) + 1L]] <- cbind(key, comparisons, arm = arm, chr_lo = intervals[1L, ],
                                             chr_hi = intervals[2L, ])
        }
    }
    # Use the same chromosome draws for PC1 and each other assay.
    for (name in c("hmc","mc","u10_near","u10_trans","raw_color","fraction")) {
        limits <- quantile(by_mark$pc - by_mark[[name]], c(.025,.5,.975), names = FALSE)
        gaps[[length(gaps) + 1L]] <- data.table(match = form, pc_minus = name, chr_lo = limits[1L],
                                              median = limits[2L], chr_hi = limits[3L])
    }
    chromosome_draw[[form]] <- list(draws = draws, ratios = by_mark)
}
summary <- rbindlist(ratio)
print(summary[match == "mid"])
saveRDS(list(choices = choices, genomic = chromosome_draw), file.path(out, "development_draws.rds"))
write_precise(summary, file.path(out, "development_ratios.tsv"))
write_precise(rbindlist(gaps), file.path(out, "development_gaps.tsv"))
write_precise(rbindlist(labels), file.path(out, "label_permutations.tsv"))
write_precise(rbindlist(arms), file.path(out, "arms.tsv"))
cat("Saved ratios, exact assignments and arm-specific effects in", out, "\n")
