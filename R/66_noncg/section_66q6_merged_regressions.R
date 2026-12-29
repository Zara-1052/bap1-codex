# 66_noncg/section_66q6_merged_regressions.R
# How much of the historical GST association can be recovered from merged tracks?
# Unit  one tested GST interval on chr1–19, X or Y, with all merged measurements
# Inputs  66q2 directly integrated signal and 66q3 annotation
# Outputs  66_noncg/tables/{legacy_signals.rds,legacy_constants.tsv,
#          legacy_bw_qc.tsv,legacy_models.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66q6_merged_regressions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
folder <- file.path(out,"legacy_tracks")
peaks <- readRDS(file.path(out,"legacy56/measured.rds"))
histone <- c("k27me3","k27ac","k119ub","atac","k4me3","k36me3","k27me1")
marks <- c("mecp2","cg_mc","cg_hmc",histone)
keep <- peaks$Chr %in% paste0("chr",c(1:19,"X","Y"))
g <- peaks[keep, .(chr = Chr, start = Start - 1L, end = End, prior_Fold = Fold, prior_FDR = FDR,
         cg_mc_log2fc, residual, mecp2_class, cg_class)]
stopifnot(!anyDuplicated(g, by = c("chr","start","end")))

# 66q6.1  Integrate all canonical intervals and derive two distinct offsets
# A control level uses the fifth percentile among positive controls only.
# A genotype ratio uses all positive values in either genotype.
qc <- constants <- list()
for (mark in marks) {
    for (condition in c("ctrl","mut")) {
        name <- paste(mark,condition,sep = "_")
        x <- readRDS(file.path(folder,paste0(name,".rds")))
        stopifnot(identical(x$rows, which(keep)))
        g[, (name) := x$direct]
        qc[[name]] <- x$summary
    }
    a <- g[[paste0(mark,"_ctrl")]]
    b <- g[[paste0(mark,"_mut")]]
    level_offset <- max(1e-6, quantile(a[a > 0],.05))
    ratio_offset <- max(1e-6, quantile(c(a[a > 0],b[b > 0]),.05))
    g[, (paste0(mark,"_lfc")) := log2((b + ratio_offset) / (a + ratio_offset))]
    g[, (paste0(mark,"_log")) := log2(a + level_offset)]
    constants[[mark]] <- data.table(mark,pseudo_log = level_offset,pseudo_lfc = ratio_offset,
                                      n_ctrl = sum(a > 0), n_mut = sum(b > 0))
}
print(rbindlist(constants))
print(quantile(abs(g$cg_mc_lfc - g$cg_mc_log2fc),c(0,.5,.9,.95,.99,1)))
saveRDS(g, file.path(out, "legacy_signals.rds"))
write_precise(rbindlist(constants),file.path(out,"legacy_constants.tsv"))
write_precise(rbindlist(qc),file.path(out,"legacy_bw_qc.tsv"))

# 66q6.2  Keep the response, level versus shift and predictor sets separate
# In the change analysis the CG-only reference uses only 5mCG. The full
# comparison adds both 5mCG and 5hmCG to seven other chromatin signals.
binding <- list(CG = c("cg_mc_log","cg_hmc_log"), chrom = paste0(histone,"_log"))
binding$both <- c(binding$chrom,binding$CG)
change <- list(CG = "cg_mc_lfc", chrom = paste0(histone,"_lfc"))
change$both <- c(change$chrom,"cg_mc_lfc","cg_hmc_lfc")
outcomes <- c(binding = "mecp2_log",change = "prior_Fold")
fit_sets <- list(binding = binding, change = change)
rows <- coefficients <- list()
for (kind in names(outcomes)) {
    y <- g[[outcomes[[kind]]]]
    for (model in names(fit_sets[[kind]])) {
        columns <- fit_sets[[kind]][[model]]
        x <- cbind(intercept = 1, as.matrix(g[, ..columns]))
        stopifnot(all(is.finite(y)), all(is.finite(x)))
        fitted <- lm.fit(x, y)
        stopifnot(fitted$rank == ncol(x))
        r2 <- 1 - sum(fitted$residuals^2) / sum((y - mean(y))^2)
        id <- paste(kind, model)
        rows[[id]] <- data.table(kind,model,n = length(y),R2 = r2,predictors = paste(columns,collapse = " "))
        coefficients[[id]] <- data.table(kind,model,term = colnames(x),beta = as.numeric(fitted$coefficients))
    }
}
print(rbindlist(rows))
write_precise(rbindlist(rows),file.path(out,"legacy_models.tsv"))
write_precise(rbindlist(coefficients),file.path(out,"legacy_coefficients.tsv"))
saveRDS(fit_sets,file.path(out,"legacy_predictors.rds"))
cat("Saved the complete merged signal and six in-sample comparisons in", out, "\n")
