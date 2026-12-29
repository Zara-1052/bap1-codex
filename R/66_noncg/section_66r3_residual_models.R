# 66_noncg/section_66r3_residual_models.R
# Does the GST relationship with reference CH depend on how 5mCG is fitted?
# Unit  one observed GST interval with local 5mCG and Fold
# Inputs  66q3 5mCG log ratios, 66r1 recreated laboratory signal TSV
# Outputs  66_noncg/tables/legacy58/{residuals.rds,regression.tsv,
#          regression_bootstrap.tsv,association.tsv,residual_sample.tsv.gz}
# Working directory  research/R. Rscript 66_noncg/section_66r3_residual_models.R

suppressPackageStartupMessages({ library(data.table); library(quantreg) })
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy58"
key <- c("chr","start","end")
signals <- read.delim(file.path(out,"signal.tsv.gz"),stringsAsFactors = FALSE)
gst <- readRDS("66_noncg/tables/legacy56/measured.rds")
# The older TSV transferred 15 significant digits before merging.
input <- gst[,.(chr = Chr,start = Start,end = End,cg_mc_log2fc)]
input[is.finite(cg_mc_log2fc),cg_mc_log2fc := as.numeric(sprintf("%.15g",cg_mc_log2fc))]
stopifnot(!anyDuplicated(signals[key]),!anyDuplicated(input,by = key))
unmatched <- as.data.table(signals)[!input,on = key]
if (nrow(unmatched)) { print(unmatched[1]); stop("Unmatched original peak") }

# 66r3.1  Use the base R merge order because the seeded residual
# intervals draw row numbers within groups. Confirm complete measurements.
peaks <- as.data.table(merge(signals,as.data.frame(input),by = key,all.x = TRUE))
valid <- is.finite(peaks$Fold) & is.finite(peaks$cg_mc_log2fc)
print(peaks[, .N,by = .(mecp2_class,available = is.finite(cg_mc_log2fc))])
eligible <- peaks[valid]
model <- lm(Fold ~ cg_mc_log2fc,data = eligible)
robust <- rq(Fold ~ cg_mc_log2fc,data = eligible,tau = .5)
peaks[, ols_residual := residual]
peaks[which(valid),qr_residual := residuals(robust)]
similarity <- cor(peaks$ols_residual[valid],peaks$qr_residual[valid],method = "spearman")
fits <- data.table(model = c("OLS","Quantile (tau=0.5)"),
             intercept = c(coef(model)[1],coef(robust)[1]),slope = c(coef(model)[2],coef(robust)[2]),
             r_squared = c(summary(model)$r.squared,NA_real_),n = sum(valid), residual_cor_spearman = similarity)
print(fits)
saveRDS(peaks,file.path(out,"residuals.rds"))
write_precise(fits,file.path(out,"regression.tsv"))

# 66r3.2  Compare the historical pooled and gain-only Spearman correlations
# This stage conditions on GST direction and does not estimate a mechanism.
compare <- function(x) {
    test <- cor.test(x$ols_residual,x$ecker_ch,method = "spearman",exact = FALSE)
    data.table(n = nrow(x),rho = unname(test$estimate),p = test$p.value)
}
both <- peaks[mecp2_class != "Not Significant" & is.finite(ols_residual) & is.finite(ecker_ch)]
association <- rbindlist(list(all_significant = compare(both),
       gain = compare(both[mecp2_class == "MeCP2 Up"]),loss = compare(both[mecp2_class == "MeCP2 Down"])),idcol = "population")
print(association)
write_precise(association,file.path(out,"association.tsv"))
display <- peaks[valid & is.finite(ols_residual) & is.finite(qr_residual)]
set.seed(42L)
if (nrow(display) > 20000L) display <- display[sample(nrow(display),20000L)]
write_precise(display[,.(chr,start,end,ols_residual,qr_residual)],file.path(out,"residual_sample.tsv.gz"))

# 66r3.3  Repeat the unreported peak-resampling test at the same size
# The original unseeded 1,000-draw xy bootstrap did not retain its
# assignments. These regenerated SEs are separate from the fixed fit.
set.seed(2026L)
boot <- summary(robust,se = "boot",R = 1000L)
estimates <- as.data.table(boot$coefficients,keep.rownames = "term")
print(estimates)
write_precise(estimates,file.path(out,"regression_bootstrap.tsv"))
cat("Saved residuals and both correlation populations in",out,"\n")
