# 34_regional/section_34h_prior_marks.R
# Which genes support the earlier six-mark association with 5mCG gains?
# Unit  one gene in the laboratory's adult Biomodal profile
# Inputs  combined gene profile, 66t3 reconstructed tests and H3K36me2 summary
# Outputs  34_regional/tables/legacy_* including model, gene labels and support
# Working directory  research/R. Rscript 34_regional/section_34h_prior_marks.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
lab <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"),
                 "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
out <- "34_regional/tables"
folds <- c("atac_fold", "k27ac_fold", "k27me3_fold", "k119ub_fold", "me2_fold", "me3_fold")
cutoff <- .05
fdr <- c("k119ub_fdr", "atac_fdr", "k27ac_fdr", "k27me3_fdr")

# 34h.1  Keep all assayed genes and locate missing values before the model
# The laboratory profile preserves earlier gene definitions, thresholds
# and significant-peak selection. A missing fold is not evidence of no gain.
profile <- fread(file.path(lab, "h3k36_combined_gene_profile.tsv"))
binding <- fread("66_noncg/tables/legacy86/marks.tsv.gz")
me2 <- fread(file.path(lab, "h3k36me2_gene_level_summary.tsv"))
stopifnot(!anyDuplicated(profile$gene), !anyDuplicated(binding$gene), !anyDuplicated(me2$gene),
          all(me2$me2_fdr < cutoff))
unpaired <- rbindlist(list(profile = profile[!binding, on = "gene", .(gene)],
                           binding = binding[!profile, on = "gene", .(gene)]), idcol = "only_in")
print(unpaired[, .N, by = only_in])
write_precise(unpaired, file.path(out, "legacy_unpaired.tsv"))
genes <- merge(profile, binding[, c("gene", fdr), with = FALSE], by = "gene", sort = FALSE)
stopifnot(identical(genes$gene, profile$gene))
genes[, hyper := mc_sig & mc_diff > 0]
genes[, complete := complete.cases(.SD), .SDcols = folds]
genes[, missing_three := rowSums(is.na(.SD)), .SDcols = c("k119ub_fold", "me2_fold", "me3_fold")]
print(genes[, .N, by = .(hyper, complete)])
complete <- genes[complete == TRUE]
stopifnot(!anyNA(genes$hyper), all(complete$me2_fdr < cutoff))
print(complete[1, c("gene", "mc_diff", "mc_sig", "hyper", folds), with = FALSE])

# 34h.2  Recreate the original logistic model on this complete subset ------
# Each coefficient is a log odds ratio per one-unit increase in log2 fold
# at the other marks held fixed. The outcome is the earlier binary 5mCG call.
fit <- glm(hyper ~ atac_fold + k27ac_fold + k27me3_fold + k119ub_fold + me2_fold + me3_fold,
           data = complete, family = binomial())
stopifnot(fit$converged, nobs(fit) == nrow(complete))
interval <- exp(confint.default(fit))
legacy <- data.table(term = folds, estimate = coef(fit)[folds], or = exp(coef(fit)[folds]),
                   or_lower = interval[folds, 1], or_upper = interval[folds, 2],
                   p_value = coef(summary(fit))[folds, 4])
legacy[, display_name := c("ATAC-seq", "H3K27ac", "H3K27me3", "H2AK119ub", "H3K36me2", "H3K36me3")]
legacy[, sig_label := fcase(p_value < .001, "***", p_value < .01, "**", p_value < .05, "*", default = "ns")]
legacy[, is_new := term %in% c("me2_fold", "me3_fold")]
write_precise(legacy, file.path(out, "legacy_original_fit.tsv"))

# 34h.3  The independent review stopped at an absolute change in deviance
# below 1e-8. Refit by weighted least squares and retain the last weights
# because those are the weights used for the review's Wald intervals.
x <- model.matrix(fit)
y <- as.numeric(complete$hyper)
probability <- (y + .5) / 2
deviance <- function(mu) -2 * sum(ifelse(y == 1, log(mu), log1p(-mu)))
history <- deviance(probability)
for (iteration in 1:100) {
    weight <- probability * (1 - probability)
    adjusted <- qlogis(probability) + (y - probability) / weight
    beta <- qr.solve(x * sqrt(weight), adjusted * sqrt(weight))
    probability <- plogis(as.vector(x %*% beta))
    history <- c(history, deviance(probability))
    if (abs(diff(tail(history, 2))) < 1e-8) break
}
stopifnot(iteration < 100)
se <- sqrt(diag(solve(crossprod(x * sqrt(weight)))))
review <- data.table(term = folds, legacy = coef(fit)[folds], reproduced = beta[folds], SE = se[folds])
review[, `:=`(OR = exp(reproduced), lo = exp(reproduced - 1.959964 * SE),
              hi = exp(reproduced + 1.959964 * SE), genes = nrow(complete), n_hyper = sum(complete$hyper))]
print(review)
write_precise(review, file.path(out, "legacy_6mark.tsv"))
saveRDS(list(gene = complete$gene, design = x, hyper = y, deviance = history, final_weight = weight,
             coefficients = beta, probability = probability), file.path(out, "legacy_model.rds"))

# 34h.4  Reconstruct labels and count unavailable mark tests ---------------
# The ordered rule gives U+K3 priority over U+K2 when all three marks rise.
# These classes summarize simultaneous calls. They cannot identify enzymes.
called <- function(q, fold) !is.na(q) & !is.na(fold) & q < cutoff & fold > 0
genes[, k119ub_gained := called(k119ub_fdr, k119ub_fold)]
genes[, me2_gained := called(me2_fdr, me2_fold)]
genes[, me3_gained := called(me3_fdr, me3_fold)]
genes[, me2_lost := called(me2_fdr, -me2_fold)]
genes[, me3_lost := called(me3_fdr, -me3_fold)]
genes[, coordinated := hyper & hmc_sig & hmc_diff < 0]
genes[, label := fcase(k119ub_gained & me3_gained, "U+K3", k119ub_gained & me2_gained, "U+K2",
                       k119ub_gained, "U", me3_gained, "K3", me2_gained, "K2", default = "unknown")]
hyper <- genes[hyper == TRUE]
print(hyper[label == "unknown", .N, by = missing_three])
saveRDS(genes, file.path(out, "legacy_genes.rds"))
groups <- c(list(all = genes, complete = complete, hyper = hyper), split(hyper, hyper$label))
support <- rbindlist(lapply(groups, function(d) {
    available <- as.list(colSums(!is.na(d[, ..folds])))
    as.data.table(c(list(genes = nrow(d), hyper = sum(d$hyper), complete = sum(d$complete)), available,
        list(all_three_missing = sum(d$missing_three == 3), any_three_missing = sum(d$missing_three > 0),
             me2_sig = sum(d$me2_fdr < cutoff, na.rm = TRUE))))
}), idcol = "group")
print(support)
write_precise(support, file.path(out, "legacy_6mark_support.tsv"))
cat("Saved the six-mark model, complete-case IDs and label support to", out, "\n")
