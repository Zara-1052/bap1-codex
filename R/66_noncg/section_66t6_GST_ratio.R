# 66_noncg/section_66t6_GST_ratio.R
# How much GST change is associated with the DNA change ratio at fixed H2AK119ub?
# Unit  one gene with an assigned GST peak, two measurable DNA marks and finite H2AK119ub
# Inputs  66t2 all GST genes and gene-body signals, 66t3 paired DNA measurements
# Outputs  66_noncg/tables/legacy86/ratio_*.tsv and ratio_rows.tsv.gz
# Working directory  research/R. Rscript 66_noncg/section_66t6_GST_ratio.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
annotation <- readRDS(file.path(out,"gene_marks.rds"))$genes
all <- readRDS(file.path(out,"gst_assignment.rds"))
minimum_h <- .001
# Both quantities passed through a TSV before the historical calculation.
as_stored <- function(x) as.numeric(sprintf("%.15g",x))
dna <- annotation[,.(gene,chr,start,end,mc_diff = as_stored(mc_diff),hmc_diff = as_stored(hmc_diff))]
gst <- all$gene[,.(gene,mecp2_mean_fold = simple)]
ub <- all$matrix[,.(gene,gb_log2fc)]

# 66t6.1  A positive ratio requires opposite signs, in either direction
# Use the unweighted Fold over all assigned peaks, without imposing the
# other panels' nearest peak or 5mCG significance gate.
d <- ub[gst[dna,on = "gene"],on = "gene"]
stopifnot(!anyDuplicated(d$gene))
d[, available := is.finite(mc_diff) & is.finite(hmc_diff) & is.finite(mecp2_mean_fold) & is.finite(gb_log2fc)]
d[, meth_ratio := mc_diff / (-hmc_diff)]
d[, reason := fcase(!available,"missing assay",abs(hmc_diff) <= minimum_h,"small 5hmCG denominator",
               !is.finite(meth_ratio) | meth_ratio <= 0,"nonpositive or undefined ratio",default = "included")]
print(d[, .N,by = reason])
write_precise(d[reason != "included"],file.path(out,"ratio_exclusions_full.tsv.gz"))
ratios <- d[reason == "included"]
ratios[, log2_ratio := log2(meth_ratio)]
ratios[, direction := fifelse(mc_diff > 0,"higher 5mCG","lower 5mCG")]
print(ratios[,.(n = .N,above_one = sum(meth_ratio > 1),below_one = sum(meth_ratio < 1)),by = direction])

# 66t6.2  Inspect the dose-response and the order of neighboring quintiles
# Each gene receives one vote. A boundary belongs to the lower quintile.
breaks <- quantile(ratios$log2_ratio,seq(0,1,.2))
ratios[, ratio_quintile := cut(log2_ratio,breaks,include.lowest = TRUE,labels = FALSE)]
quintiles <- ratios[,.(n = .N,median_log2_ratio = median(log2_ratio),median_mecp2 = median(mecp2_mean_fold),
       mean_mecp2 = mean(mecp2_mean_fold),q25_mecp2 = quantile(mecp2_mean_fold,.25),
       q75_mecp2 = quantile(mecp2_mean_fold,.75)),by = ratio_quintile][order(ratio_quintile)]
quintiles[, wilcox_p_vs_next := NA_real_]
for (q in 1:4) {
    test <- wilcox.test(ratios[ratio_quintile == q,mecp2_mean_fold],ratios[ratio_quintile == q + 1L,mecp2_mean_fold])
    quintiles[ratio_quintile == q,wilcox_p_vs_next := test$p.value]
}
print(quintiles)
write_precise(ratios[order(-log2_ratio)],file.path(out,"ratio_rows.tsv.gz"))
write_precise(quintiles,file.path(out,"ratio_quintiles.tsv"))

# 66t6.3  Partition only the additive model and compare an interaction
# at the same genes. The displayed 0.0% for the ratio is rounded.
fit_models <- function(x) {
    fit <- list("K119ub only" = lm(mecp2_mean_fold ~ gb_log2fc,data = x),
                "Ratio only" = lm(mecp2_mean_fold ~ log2_ratio,data = x),
                "K119ub + Ratio" = lm(mecp2_mean_fold ~ gb_log2fc + log2_ratio,data = x),
                "K119ub * Ratio" = lm(mecp2_mean_fold ~ gb_log2fc * log2_ratio,data = x))
    models <- rbindlist(lapply(fit,function(f) {
        s <- summary(f)
        stat <- s$fstatistic
        data.table(n = nobs(f),r_squared = s$r.squared,adj_r_squared = s$adj.r.squared,aic = AIC(f),
             f_stat = unname(stat[1]),f_p = pf(stat[1],stat[2],stat[3],lower.tail = FALSE))
    }),idcol = "model")
    r <- models$r_squared
    partition <- data.table(component = c("K119ub unique","Shared","Ratio unique","Unexplained"),
                       fraction = c(r[3]-r[2],r[1]+r[2]-r[3],r[3]-r[1],1-r[3]))
    partition[, pct := sprintf("%.1f%%",fraction * 100)]
    list(models = models,fit = fit,partition = partition)
}
original <- fit_models(ratios)
increasing_mc <- fit_models(ratios[mc_diff > 0])
decreasing_mc <- fit_models(ratios[mc_diff < 0])
both <- list(all = original,higher_mc = increasing_mc,lower_mc = decreasing_mc)
components <- rbindlist(lapply(both,"[[","partition"),idcol = "direction")
models <- rbindlist(lapply(both,"[[","models"),idcol = "direction")
print(components)
write_precise(components,file.path(out,"ratio_partition.tsv"))
write_precise(models,file.path(out,"ratio_models.tsv"))

# 66t6.4  Standardized predictors and rank summaries on the original set
z <- lm(mecp2_mean_fold ~ scale(gb_log2fc) + scale(log2_ratio),data = ratios)
beta <- summary(z)$coefficients[-1,,drop = FALSE]
ci <- confint(z)[-1,]
standardized <- data.table(predictor = c("K119ub log2FC","log2(mC/hmC ratio)"),
                   beta = beta[,1],se = beta[,2],ci_lo = ci[,1],ci_hi = ci[,2],p = beta[,4])
write_precise(standardized,file.path(out,"ratio_standardized.tsv"))
rho <- function(a,b) cor.test(a,b,method = "spearman",exact = FALSE)
tests <- list(rho(ratios$log2_ratio,ratios$mecp2_mean_fold),rho(ratios$gb_log2fc,ratios$mecp2_mean_fold),
             rho(ratios$gb_log2fc,ratios$log2_ratio),kruskal.test(mecp2_mean_fold ~ ratio_quintile,data = ratios))
a <- summary(original$fit[[2]])$coefficients[2,]
b <- summary(original$fit[[4]])$coefficients[4,]
statistics <- data.table(test = c("Spearman (log2_ratio vs MeCP2)","Spearman (K119ub vs MeCP2)",
      "Spearman (K119ub vs ratio)","Kruskal-Wallis (quintiles)","OLS (MeCP2 ~ ratio)","Interaction (K119ub x ratio)"),
    statistic = c(vapply(tests[1:3],function(x) sprintf("rho = %.3f",x$estimate),""),
             sprintf("H = %.1f",tests[[4]]$statistic),
             sprintf("slope = %.4f, R2 = %.4f",a[1],original$models$r_squared[2]),sprintf("est = %+.4f",b[1])),
    p_value = c(vapply(tests,function(x) x$p.value,0),a[4],b[4]),n = nrow(ratios))
print(statistics)
write_precise(statistics,file.path(out,"ratio_statistics.tsv"))
cat("Saved both ratio directions, quintiles and all four models in",out,"\n")
