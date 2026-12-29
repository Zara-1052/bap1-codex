# 66_noncg/section_66q3_legacy_response.R
# Did the earlier GST gain set require higher local CG 5mC signal?
# Unit  each GST peak with paired CG tracks on an available chromosome
# Inputs  66q1 complete test annotation and 66q2 merged control and mutant 5mCG
# Outputs  66_noncg/tables/legacy56/{annotated.tsv.gz,candidates.tsv.gz,
#          historical_annotated.tsv.gz,historical_candidates.tsv.gz,classes.tsv,
#          regression.tsv,rank_tests.tsv,measured.rds}
# Working directory  research/R. Rscript 66_noncg/section_66q3_legacy_response.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables/legacy56"
tracks <- "66_noncg/tables/legacy_tracks"
labels <- readRDS(file.path(folder,"dmr_assignments.rds"))
d <- labels$peaks[, .(Chr,Start,End,Fold,FDR,Conc_mut,Conc_ctrl,SYMBOL,annotation)]
ctrl <- readRDS(file.path(tracks,"cg_mc_ctrl.rds"))
mut <- readRDS(file.path(tracks,"cg_mc_mut.rds"))
stopifnot(identical(ctrl$rows, mut$rows), nrow(d) == length(ctrl$historical))

# 66q3.1  The BigWig integration averages signal over the entire peak
# length. Uncovered bases contribute zero. An unrepresented contig has
# no measurement. Use the fifth percentile of the positive pooled values.
d[, `:=`(cg_mc_ctrl = ctrl$historical, cg_mc_mut = mut$historical)]
positive <- c(d$cg_mc_ctrl, d$cg_mc_mut)
positive <- positive[is.finite(positive) & positive > 0]
offset <- max(1e-6, quantile(positive,.05))
d[, cg_mc_log2fc := log2((cg_mc_mut + offset) / (cg_mc_ctrl + offset))]
eligible <- is.finite(d$Fold) & is.finite(d$cg_mc_log2fc)
cat("Offset", offset, "eligible", sum(eligible), "without an estimate", sum(!eligible), "\n")
print(d[!eligible, .N, by = Chr])

# 66q3.2  Fit fold as a function of CG change over the measured intervals
# The residual is the observed GST fold minus the fitted value. A large
# residual alone identifies no methylation context or recruitment pathway.
fit <- lm(Fold ~ cg_mc_log2fc, data = d[eligible])
model <- summary(fit)
f <- model$fstatistic
coefficient <- model$coefficients
parameters <- data.table(term = rownames(coefficient), estimate = coefficient[,1],
     std_error = coefficient[,2], t_value = coefficient[,3], p_value = coefficient[,4],
     r_squared = model$r.squared, adj_r_squared = model$adj.r.squared, f_statistic = f[1],
     f_pvalue = pf(f[1],f[2],f[3],lower.tail = FALSE), n = nobs(fit), offset)
d[, `:=`(predicted_fold = NA_real_,residual = NA_real_)]
# The archived fit exported predict() and the QR residual independently.
# For the pivot rows these need not sum exactly to Fold after rounding.
d[eligible, `:=`(predicted_fold = as.numeric(predict(fit)), residual = as.numeric(residuals(fit)))]
print(parameters)
write_precise(parameters,file.path(folder,"regression.tsv"))

# 66q3.3  Candidate status comes from the CG signal and DiffBind, not
# the overlapping gene body's direction. Correct the annotation separately.
d[, mecp2_class := labels$summary$mecp2_class]
d[, cg_class := fcase(cg_mc_log2fc > 0,"CG Increase",cg_mc_log2fc < 0,"CG Decrease",default = "CG Unchanged")]
d[, dmr_overlap := labels$summary$corrected]
old <- copy(d)
old[, dmr_overlap := labels$summary$original]
candidates <- function(table) table[mecp2_class == "MeCP2 Up" & is.finite(cg_mc_log2fc) & cg_mc_log2fc <= 0][order(FDR)]
historical <- candidates(old)
new <- candidates(d)
stopifnot(identical(historical[, !"dmr_overlap"], new[, !"dmr_overlap"]))
print(new[1:3])
cat(nrow(new), "selected intervals,", sum(new$dmr_overlap != historical$dmr_overlap), "changed DMR labels\n")
write_precise(old,file.path(folder,"historical_annotated.tsv.gz"))
write_precise(d,file.path(folder,"annotated.tsv.gz"))
write_precise(historical,file.path(folder,"historical_candidates.tsv.gz"))
write_precise(new,file.path(folder,"candidates.tsv.gz"))
saveRDS(d,file.path(folder,"measured.rds"))

# 66q3.4  Summarize direction and bulk signal, and repeat the original
# nominal Wilcoxon tests, which treat peaks as independent observations.
up <- d[mecp2_class == "MeCP2 Up"]
down <- d[mecp2_class == "MeCP2 Down"]
classes <- list("CG-Concordant" = up[cg_mc_log2fc > 0], "Non-CG Candidate" = new, "Total MeCP2-Up" = up)
summary <- rbindlist(lapply(classes, function(x) x[, .(n_peaks = .N, pct = 100 * .N / nrow(up),
          mean_mecp2_fold = mean(Fold, na.rm = TRUE), mean_cg_log2fc = mean(cg_mc_log2fc, na.rm = TRUE),
          mean_residual = mean(residual, na.rm = TRUE))]), idcol = "category")
print(summary)
write_precise(summary,file.path(folder,"classes.tsv"))
nominal <- function(x, y = NULL) {
    a <- x[is.finite(x)]
    b <- if (is.null(y)) NULL else y[is.finite(y)]
    test <- wilcox.test(a,b,mu = 0)
    data.table(n = length(a), n_other = length(b), median = median(a),
               other_median = if (length(b)) median(b) else NA_real_, statistic = unname(test$statistic), p_value = test$p.value)
}
tests <- list(CG_control = nominal(up$cg_mc_ctrl, down$cg_mc_ctrl),
              CG_mutant = nominal(up$cg_mc_mut, down$cg_mc_mut),
              gain_residual = nominal(up$residual), loss_residual = nominal(down$residual))
print(rbindlist(tests,idcol = "comparison"))
write_precise(rbindlist(tests,idcol = "comparison"), file.path(folder,"rank_tests.tsv"))
cat("Saved the full regression and original and corrected annotations in",folder,"\n")
