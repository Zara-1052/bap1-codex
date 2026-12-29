# 37_nuclear/section_37y2_direct_ridge.R
# Does PC1 predict adult 5hmCG share after accounting for local nuclear RNA?
# Unit  one 25 kb bin on a held-out autosome
# Inputs  34f axis25, 34q2 rna25 and 34r1 variable lists
# Outputs  37_nuclear/tables/review/{ridge_scores,ridge_terms,ridge_gains}.tsv
#          and ridge_forecasts.rds
# Working directory  research/R
# Rscript 37_nuclear/section_37y2_direct_ridge.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
folder <- "34_regional/tables"
out <- "37_nuclear/tables/review"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
coordinates <- c("chrom", "start", "end")
models <- c("base", "base_P", "base_RNA", "base_RNA_P", "base_RNA_P_noU")
terms <- fread(file.path(folder, "rna_adjust_variables.tsv"))[model %in% models]
target <- c(fraction = "adult_fraction_response", total = "adult_total_response")
penalty <- .02

# 37y2.1  Rejoin the independently measured rows in their original order ---
# Both outcomes are mutant minus control, in percentage points. The
# fraction is 5hmCG's share of modified CG, the total is 5mCG plus 5hmCG.
dna <- readRDS(file.path(folder, "axis25.rds"))
rna <- readRDS(file.path(folder, "rna25.rds"))
eligible <- dna[ncg >= 10]
excluded <- dna[ncg < 10 | is.na(ncg), .(chrom, start, end, ncg)]
cat(nrow(excluded), "bins outside the common-CpG criterion\n")
print(head(excluded, 3L))
stopifnot(!anyDuplicated(eligible, by = coordinates), !anyDuplicated(rna, by = coordinates),
          nrow(eligible) == nrow(rna))
for (field in coordinates) {
    different <- which(eligible[[field]] != rna[[field]])
    if (length(different)) {
        print(eligible[different[1], ..coordinates])
        print(rna[different[1], ..coordinates])
        stop("Different DNA and RNA position")
    }
}
rna[, cov_delta_activity := cov_change * cov_mean]
rna[, cov_mean_sq := cov_mean^2]
rna[, cov_fold_activity := cov_logfold * cov_log]
rna[, cov_log_sq := cov_log^2]
rna[, cov_size := log1p(cov_count)]
rna[, cov_detected := as.integer(cov_count > 0)]
rna_columns <- setdiff(names(rna), coordinates)
d <- cbind(eligible, rna[, ..rna_columns])
stopifnot(!anyDuplicated(names(d)), all(terms$feature %in% names(d)),
          !anyDuplicated(terms, by = c("model", "feature")), !any(terms$feature %in% target))
observed <- as.matrix(d[, unname(target), with = FALSE])
colnames(observed) <- names(target)
print(terms[, .(n_predictors = .N), by = model])

# 37y2.2  Train on a full matrix of the other 18 chromosomes ---------------
# This is a direct check of the subtraction shortcut in 34r3. Use the
# training mean and population SD for every predictor. The intercept is
# free of shrinkage. The two DNA outcomes have separate coefficients.
direct_fit <- function(x, y, held, penalty) {
    train <- x[!held, , drop = FALSE]
    center <- colMeans(train)
    centered <- sweep(train, 2L, center)
    spread <- sqrt(colMeans(centered^2))
    spread[spread == 0] <- 1
    standardized <- sweep(centered, 2L, spread, "/")
    test <- sweep(sweep(x[held, , drop = FALSE], 2L, center), 2L, spread, "/")
    outcome <- y[!held, , drop = FALSE]
    baseline <- colMeans(outcome)
    outcome <- sweep(outcome, 2L, baseline)
    gram <- crossprod(standardized)
    alpha <- nrow(standardized) * penalty
    diag(gram) <- diag(gram) + alpha
    triangular <- chol(gram)
    rhs <- crossprod(standardized, outcome)
    beta <- backsolve(triangular, forwardsolve(t(triangular), rhs))
    dimnames(beta) <- list(colnames(x), colnames(y))
    prediction <- sweep(test %*% beta, 2L, baseline, "+")
    coefficients <- data.table(term = colnames(x), center, scale = spread,
        fraction = beta[, "fraction"], total = beta[, "total"], n_training = nrow(train), alpha,
        baseline_fraction = baseline[["fraction"]], baseline_total = baseline[["total"]])
    list(prediction = prediction, terms = coefficients)
}
basic <- terms[model == "base", feature]
example <- direct_fit(as.matrix(d[, ..basic]), observed, d$chrom == "chr1", penalty)
print(head(example$terms, 3))
print(head(example$prediction, 3))

# 37y2.3  Score every held-out row once for each competing predictor set ---
# Compare the sum of squared prediction errors with the total variation
# around the mean of the measured response over all eligible bins.
chromosomes <- unique(d$chrom)
stopifnot(setequal(chromosomes, paste0("chr", 1:19)))
forecasts <- d[, .(chrom, start, end, adult_fraction_response, adult_total_response)]
coefficients <- scores <- list()
for (name in models) {
    fields <- terms[model == name, feature]
    x <- as.matrix(d[, ..fields])
    predicted <- matrix(NA_real_, nrow(d), ncol(observed), dimnames = dimnames(observed))
    for (ch in chromosomes) {
        held <- d$chrom == ch
        fit <- if (name == "base" && ch == "chr1") example else direct_fit(x, observed, held, penalty)
        predicted[held, ] <- fit$prediction
        coefficients[[paste(name, ch)]] <- cbind(data.table(model = name, chrom = ch), fit$terms)
    }
    stopifnot(all(is.finite(predicted)))
    q2 <- 1 - colSums((observed - predicted)^2) / colSums(sweep(observed, 2L, colMeans(observed))^2)
    scores[[name]] <- data.table(model = name, outcome = names(q2), n = nrow(x), q2 = q2)
    print(scores[[name]])
    for (label in names(target)) forecasts[, (paste(name, label, sep = "_")) := predicted[, label]]
}
scores <- rbindlist(scores)
coefficients <- rbindlist(coefficients)
# PC1 enters the first two comparisons. The third tests the remaining
# contribution of H2AK119ub after PC1 and RNA are both available.
gains <- scores[, .(
    PC1_before_RNA = q2[model == "base_P"] - q2[model == "base"],
    PC1_after_RNA = q2[model == "base_RNA_P"] - q2[model == "base_RNA"],
    ub_after_both = q2[model == "base_RNA_P"] - q2[model == "base_RNA_P_noU"]
), by = outcome]
print(gains)
write_precise(scores, file.path(out, "ridge_scores.tsv"))
write_precise(coefficients, file.path(out, "ridge_terms.tsv"))
write_precise(gains, file.path(out, "ridge_gains.tsv"))
saveRDS(forecasts, file.path(out, "ridge_forecasts.rds"))
cat("Saved predictions from", length(models) * length(chromosomes), "training sets in", out, "\n")
