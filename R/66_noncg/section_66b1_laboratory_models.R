# 66_noncg/section_66b1_laboratory_models.R
# Which CH and CA gene-body changes did the earlier laboratory pipeline call?
# Unit  a gene tested separately in each sequence context, with eight libraries
# Inputs  66a1 identities and 66a2 count matrices, including full-precision lambda
# Outputs  66_noncg/tables/lab/{CH,CA}_*.tsv.gz, fitted diagnostics and two PDFs
# Working directory  research/R. Use the retained edgeR 4.0.16 environment.
# R_LIBS_USER=/data2/codex/work/retained/noncg/rlib Rscript 66_noncg/section_66b1_laboratory_models.R

source("66_noncg/edge_gene_fit.R")
stopifnot(setEdge == "4.0.16", setLimma == "3.58.1")
out <- "66_noncg/tables"
folder <- file.path(out, "lab")
figures <- "66_noncg/figures"
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, showWarnings = FALSE)
metadata <- read_design(out)
data <- readRDS(file.path(out, "deep_observations.rds"))
labels <- c("CH","CA")
annotation <- c("gene_name","gene_id","chr","start","end","strand","gene_type","gene_length")
alpha <- .05

# 66b1.1  Use the per-context lambda input read directly from its aggregate
# table. Section 66b2 reproduces the review's separate metadata round trip.
# The sex term uses females as reference. Positive genotype coefficients
# mean higher protected counts in mutant at fixed coverage and covariates.
laboratory_fit <- function(context) {
    counts <- data$counts[[context]]
    keep <- data$genes[[paste0(context, "_pass")]]
    samples <- copy(metadata)
    samples[, lambda_ch_rate := data$lambda[[context]]]
    design <- model.matrix(~ genotype + sex + lambda_ch_rate, samples)
    rownames(design) <- samples$sample_id
    observations <- protected_counts(counts, keep, samples$sample_id)
    fitted <- test_genotype(observations, design)
    print(design)
    # The descriptive fraction averages each set of four separate
    # libraries. The model above retains the actual count denominators.
    fraction <- observations$protected / observations$available
    d <- data$genes[keep, ..annotation]
    d[, mch_ctrl := rowMeans(fraction[, 1:4])]
    d[, mch_mut := rowMeans(fraction[, 5:8])]
    d[, mch_diff := mch_mut - mch_ctrl]
    names <- paste0(samples$sample_id, "_mch")
    d[, (names) := as.data.table(fraction)]
    d[, n_ch_sites_mean := rowMeans(counts$n_ch_sites[keep, ])]
    d[, total_coverage_mean := rowMeans(observations$available)]
    stopifnot(identical(d$gene_id, fitted$estimates$gene_id))
    d <- cbind(d, fitted$estimates[, !"gene_id"])
    d[, p_bonferroni := pmin(edger_pval * .N, 1)]
    d[, `:=`(sig_bonferroni = p_bonferroni < alpha, sig_fdr005 = edger_fdr < .05, sig_fdr010 = edger_fdr < .10)]
    write_precise(cbind(d[, .(gene_name, gene_id)], as.data.table(fraction)),
                  file.path(folder, paste0(context, "_sample_matrix.tsv.gz")))
    setorder(d, edger_pval)
    write_precise(d, file.path(folder, paste0(context, "_differential.tsv.gz")))
    saveRDS(fitted, file.path(folder, paste0(context, "_model.rds")))
    list(counts = observations, estimates = d, fitted = fitted)
}
ch <- laboratory_fit("CH")
print(ch$estimates[1:5, .(gene_id,gene_name,mch_ctrl,mch_mut,edger_logFC,edger_fdr)])
ca <- laboratory_fit("CA")

# 66b1.2  Inspect dispersion, observed versus expected P, and covariate
# correlations before comparing significance counts with later analyses.
diagnostics <- list()
for (context in labels) {
    analysis <- if (context == "CH") ch else ca
    z <- analysis$estimates
    y <- analysis$fitted$dispersion
    design <- analysis$fitted$design
    correlations <- cor(cbind(genotype_mut = design[, "genotypemut"], sex_F = 1 - design[, "sexM"],
                              lambda_ch_rate = design[, "lambda_ch_rate"]))
    print(correlations)
    qq <- data.table(expected = -log10(ppoints(nrow(z))), observed = -log10(z$edger_pval), gene_id = z$gene_id)
    dispersion <- data.table(gene_id = rownames(y), abundance = y$AveLogCPM,
                      common = sqrt(y$common.dispersion), tagwise = sqrt(y$tagwise.dispersion),
                      trend = sqrt(y$trended.dispersion))
    write_precise(qq, file.path(folder, paste0(context,"_qq.tsv.gz")))
    write_precise(dispersion, file.path(folder, paste0(context,"_bcv.tsv.gz")))
    inflation <- median(qchisq(1 - z$edger_pval, 1)) / qchisq(.5, 1)
    diagnostics[[context]] <- data.table(tested = nrow(z), n_bonferroni = sum(z$sig_bonferroni),
          n_q05 = sum(z$sig_fdr005), n_q10 = sum(z$sig_fdr010),
          gains = z[sig_fdr005 & edger_logFC > 0, .N], losses = z[sig_fdr005 & edger_logFC < 0, .N],
          beta25 = quantile(z$edger_logFC, .25), median = median(z$edger_logFC), beta75 = quantile(z$edger_logFC, .75),
          genotype_lambda_r = correlations[1,3], sexF_lambda_r = correlations[2,3],
          common = y$common.dispersion, median_tagwise = median(y$tagwise.dispersion),
          prior_df_median = median(y$prior.df), lambda_GC = inflation)
    pdf(file.path(figures, paste0("legacy_", context, "_diagnostics.pdf")), width = 10, height = 4.7)
    par(mfrow = c(1,2), mar = c(4.5,4.5,3,1))
    plot(qq$expected, qq$observed, xlab = "Expected -log10(P)", ylab = "Observed -log10(P)",
         pch = 16, cex = .33, col = "#21486290", main = paste(context, "genotype test"))
    abline(0,1,col = "#A13425")
    plotBCV(y, main = paste(context, "gene bodies"))
    dev.off()
}
print(rbindlist(diagnostics, idcol = "context"))
write_precise(rbindlist(diagnostics, idcol = "context"), file.path(folder, "model_summary.tsv"))
cat("Saved the original tests, matrices and diagnostics under", folder, "\n")
