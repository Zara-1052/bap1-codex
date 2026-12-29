# 34_regional/section_34o2_matched_effects.R
# Which DNA changes remain after balancing the two extreme groups?
# Unit  one library contrast across weighted bins. Pilots reuse the same mice.
# Inputs  34d and 34f measurements, 34n2 pilot comparisons, 34o1 weights
# Outputs  34_regional/tables/balance_{effects,support,pilot,samples}.tsv,
#          balance_chromosomes.rds and the same four tables under stable_tail/
# Working directory  research/R. Rscript 34_regional/section_34o2_matched_effects.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/overlap_weights.R")
out <- "34_regional/tables"
stable <- file.path(out,"stable_tail")
dir.create(stable, showWarnings = FALSE)
d <- regional_bins(out)
raw <- regional_libraries(d,out)
metadata <- fread(file.path(out,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
samples <- metadata[stage == "adult" & mark %in% dna_marks]
pilot <- readRDS(file.path(out,"pilot_tests.rds"))
weights <- readRDS(file.path(out,"balance_weights.rds"))
positions <- readRDS(file.path(out,"balance_fits.rds"))$keys
for (field in c("chrom","start","end")) {
    stopifnot(identical(d[[field]], pilot[[field]]), identical(d[[field]],positions[[field]]))
}
pilot_outcomes <- c("wgc_delta_pool","wgc_delta_common","evc_delta_pool",
                    "emseq_CA","emseq_CAC","emseq_CC","wgbs_CA","wgbs_CAC","wgbs_CC")

# 34o2.1  Measure a difference within each library before comparing genotypes
# Example for high versus low H2AK119ub change at low PC1 change. The
# outcome is a change in the classified sum, in percentage points.
one <- weights$U_1_baseline
selected <- samples[mark == "total"]
values <- as.matrix(raw[, selected$track, with = FALSE]) * 100
difference <- as.vector(crossprod(one[,"high"] - one[,"low"], values))
print(data.table(selected[, .(track,condition,sex,batch)], difference))
print(regional_model(difference,selected))

# 34o2.2  Separate library uncertainty from geographic support -----------
# A second range comes from resampling 19 whole autosomes. Chromosomes
# are in numeric order. Each resample uses the original fitted weights,
# renormalized separately in the two retained arms.
chrom <- as.integer(sub("^chr","",d$chrom))
stopifnot(identical(sort(unique(chrom)), 1:19))
np <- reticulate::import("numpy", convert = FALSE)
rng <- np$random$default_rng(75895L)
draws <- array_from_file(rng$multinomial(19L, np$array(rep(1/19,19L)), size = 4000L))
stopifnot(all(rowSums(draws) == 19L))
saveRDS(draws,file.path(out,"balance_chromosomes.rds"))
resampled_mean <- function(y, w) {
    total <- rowsum(w * y, chrom)
    denominator <- rowsum(w, chrom)
    mass <- draws %*% denominator
    stopifnot(all(mass > 0))
    as.vector((draws %*% total) / mass)
}
weighted_response <- function(w, outcome, high_column) {
    group <- samples[mark == outcome]
    y <- as.matrix(raw[, group$track, with = FALSE]) * 100
    a <- w[,high_column]
    b <- w[,"low"]
    contrast <- as.vector(crossprod(a - b,y))
    fit <- regional_model(contrast,group)
    setnames(fit, c("lo","hi"), c("library_ci_low","library_ci_high"))
    change <- d[[adult_dna[[outcome]]]]
    stopifnot(abs(fit$contrast - sum((a - b) * change)) < 1e-8)
    interval <- quantile(resampled_mean(change,a) - resampled_mean(change,b),c(.025,.975),names = FALSE)
    list(effect = data.table(outcome, mean_high = sum(a * change), mean_low = sum(b * change),
                          fit, chrom_low = interval[1L], chrom_high = interval[2L]),
         samples = data.table(outcome, sample = group$track, batch = group$batch, sex = group$sex,
                              genotype = group$condition, contrast))
}

# 34o2.3  How sensitive is estimated support to near-unit probabilities? --
# 'high' uses one minus the fitted probability as in the archived
# analysis. 'high_tail' evaluates that probability on the opposite logit
# scale. Keep both outputs. The selected bins and the fitted model stay fixed.
for (column in c("high","high_tail")) {
    support <- effects <- sample_rows <- pilot_rows <- list()
    for (id in names(weights)) {
        labels <- strsplit(id,"_",fixed = TRUE)[[1]]
        test <- balance_name(labels[1], labels[2])
        mode <- paste(labels[-(1:2)], collapse = "_")
        w <- weights[[id]]
        a <- w[,column]
        b <- w[,"low"]
        # Some observations switch arms across samples. Their overlap
        # is the common probability mass after averaging all six splits.
        support[[id]] <- data.table(test, mode, n_high = sum(a > 0), n_low = sum(b > 0),
                                  eff_high = 1/sum(a^2), eff_low = 1/sum(b^2), arm_overlap = sum(pmin(a,b)))
        for (mark in dna_marks) {
            effect <- weighted_response(w,mark,column)
            name <- paste(id,mark)
            effects[[name]] <- cbind(test = test, mode = mode, effect$effect)
            sample_rows[[name]] <- cbind(test = test, mode = mode, effect$samples)
        }
        for (metric in pilot_outcomes) {
            y <- pilot[[metric]]
            known <- is.finite(y)
            delta <- weighted.mean(y[known],a[known]) - weighted.mean(y[known],b[known])
            pilot_rows[[paste(id,metric)]] <- data.table(test,mode,outcome = metric,contrast = delta)
        }
    }
    destination <- if (column == "high") out else stable
    tests <- rbindlist(effects)
    print(tests[mode == "baseline", .(test,outcome,contrast,chrom_low,chrom_high)])
    write_precise(tests,file.path(destination,"balance_effects.tsv"))
    write_precise(rbindlist(support),file.path(destination,"balance_support.tsv"))
    write_precise(rbindlist(sample_rows),file.path(destination,"balance_samples.tsv"))
    write_precise(rbindlist(pilot_rows),file.path(destination,"balance_pilot.tsv"))
    cat("Saved group contrasts, library differences, pilot measurements and support in",destination,"\n")
}
