# 36_architecture/section_36k5_chd4_prediction.R
# Does Chd4 DNaseI add prediction after accounting for normal and mutant state?
# Unit  one supported region, with whole chromosomes withheld or rotated
# Inputs  36k4 DNaseI summaries and 36g1 molecular features
# Outputs  36_architecture/tables/{chd4_explain.tsv,chd4_rotations.tsv,
#          chd4_split.tsv,chd4_forecasts.tsv.gz,chd4_fits.rds}
# Working directory  research/R. Rscript 36_architecture/section_36k5_chd4_prediction.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/held_chromosomes.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
peak <- after_export(readRDS(file.path(out, "chd4_dnase.rds"))$regional)
d <- features$regions
effects <- features$effects
minimum <- 10L
np <- reticulate::import("numpy", convert = FALSE)
stopifnot(identical(d$idx, peak$idx))

# 36k5.1  Separate background variation from Bap1 genotype effects --------
# The response is adult 5hmCG mutant minus control. Exclude the region
# lacking DNA measurements and regions with too few external peaks.
ok <- which(is.finite(effects$hmc$adult) & peak$n >= minimum)
x <- standardize_mb(peak$mean[ok])
y <- effects$hmc$adult[ok]
chrom <- d$chrom[ok]
n <- length(y)
ages <- lapply(features$molecular$hmc, function(m) m[ok, ])
normal <- cbind(log_peaks = log(peak$n[ok]), concentration = peak$base[ok],
                profile_covariates(d)$comp[ok, ],
                as.matrix(features$axes[ok, .(neonatal, early, late, aged)]))
shared <- c("pc","transAB","u10_near","ub","ac","me3")
adult <- c("RNA_sum","RNA_sub","atac","k36me2","k36me3")
levels <- cbind(feature_columns(effects, shared, c("P12avg","base")),
                feature_columns(effects, adult, "base"))[ok, ]
deltas <- feature_columns(effects, c(shared, adult), "adult")[ok, ]
models <- list(sequence_age_identity = normal, normal_and_baseline = cbind(normal, levels),
       normal_baseline_deltas = cbind(normal, levels, deltas),
       normal_baseline_earlyDNA = cbind(normal, levels, early_h = effects$hmc$P12avg[ok],
                                      early_shift = effects$hmc$P13[ok]))
predictions <- data.table(idx = d$idx[ok], chrom, dnase = x, hmc = y)
results <- splits <- permutations <- details <- list()

# 36k5.2  Circularly rotate residuals within each chromosome ---------------
# Rejecting spatial exchangeability would still leave a possible shared
# cell-state effect. Rotate genomic order only among measured positions.
for (model in names(models)) {
    B <- models[[model]]
    xr <- adjust_profile(x, B)
    yr <- adjust_profile(y, B)
    r <- cor(xr, yr)
    rng <- np$random$default_rng(981L)
    null <- numeric(2000L)
    shift <- list()
    for (ch in paste0("chr", 1:19)) {
        first <- standardize_mb(xr)[chrom == ch]
        second <- standardize_mb(yr)[chrom == ch]
        shifts <- as.integer(array_from_file(rng$integers(as.integer(length(first)), size = length(null))))
        index <- outer(shifts, seq_along(first) - 1L, "+") %% length(first) + 1L
        permuted <- matrix(first[index], nrow = length(null))
        null <- null + as.vector(permuted %*% second) / n
        shift[[ch]] <- shifts
    }
    ci <- quantile(null, c(.025,.975), names = FALSE)
    permutations[[model]] <- data.table(model, n, r, null_lo = ci[1L], null_hi = ci[2L],
                  n_abs_ge = sum(abs(null) >= abs(r)), draws = length(null))
    details[[model]] <- list(shifts = shift, statistics = null, predictor = xr, outcome = yr)

    # 36k5.3  Compare nested out-of-sample predictions --------------------
    # Preserve the original random stream across the rotations, ridge and
    # tree checks. These draws describe sensitivity to genomic sampling.
    for (method in c("ridge","tree")) {
        fit <- if (method == "ridge") ridge_by_chromosome else boost_by_chromosome
        initial <- fit(y, B, chrom)
        extended <- fit(y, cbind(B, Chd4 = x), chrom)
        groups <- sort(unique(chrom), method = "radix")
        draws <- array_from_file(rng$multinomial(length(groups), np$array(rep(1/length(groups), length(groups))),
                                                3000L))
        colnames(draws) <- groups
        change <- prediction_gain(y, chrom, (y - initial$prediction)^2, (y - extended$prediction)^2, draws)
        key <- paste(model, method, sep = "_")
        scores <- data.table(background = model, model = method, n, partial_r = r,
                  baseline_Q2 = prediction_q2(y, initial$prediction), Q2_with_Chd4 = change$Q2,
                  gain = change$gain, chr_lo = change$chr_lo, chr_hi = change$chr_hi)
        results[[key]] <- scores
        set(predictions, j = paste0(key, "_start"), value = initial$prediction)
        set(predictions, j = paste0(key, "_plus"), value = extended$prediction)
        details[[model]][[method]] <- list(draws = draws, base = initial$coefficients, plus = extended$coefficients)
        print(scores)
    }

    # 36k5.4  Do not use the same adult controls in trajectory and response
    # Select one female and one male control to estimate the normal level.
    # In the remaining two controls and corresponding mutants estimate
    # the outcome. Retain the study's original zero-based column labels.
    for (female in 1:2) for (male in 3:4) {
        choose <- c(female, male)
        test <- setdiff(1:4, choose)
        delta <- rowMeans(ages[[4L]][, test]) - rowMeans(ages[[3L]][, test])
        late <- rowMeans(ages[[3L]][, choose])
        early <- rowMeans(ages[[1L]])
        alternatives <- list(none = B, young_level = cbind(B, early),
                         control_trajectory = cbind(B, late, early, early^2, late^2))
        for (adjustment in names(alternatives)) {
            predictor <- adjust_profile(x, alternatives[[adjustment]])
            outcome <- adjust_profile(delta, alternatives[[adjustment]])
            splits[[length(splits) + 1L]] <- data.table(background = model, CtrlF = female - 1L,
                  CtrlM = male - 1L, adjust = adjustment, partial_r = cor(predictor, outcome),
                  slope = projection_slope(predictor, outcome))
        }
    }
}
saveRDS(list(idx = d$idx[ok], designs = models, tests = details), file.path(out, "chd4_fits.rds"))
write_precise(predictions, file.path(out, "chd4_forecasts.tsv.gz"))
write_precise(rbindlist(results), file.path(out, "chd4_explain.tsv"))
write_precise(rbindlist(splits), file.path(out, "chd4_split.tsv"))
write_precise(rbindlist(permutations), file.path(out, "chd4_rotations.tsv"))
cat("Saved the Chd4 held-out comparisons and rotation distributions in", out, "\n")
