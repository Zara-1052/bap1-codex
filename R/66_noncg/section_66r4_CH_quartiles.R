# 66_noncg/section_66r4_CH_quartiles.R
# Across GST gains, does higher reference CH predict larger residual signal?
# Unit  a GST peak with a measurable CG-adjusted residual and reference CH
# Inputs  66r3 residual table
# Outputs  66_noncg/tables/legacy58/{quartiles,trends,joint}.tsv and strata.rds
# Working directory  research/R. Rscript 66_noncg/section_66r4_CH_quartiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy58"
peaks <- readRDS(file.path(out,"residuals.rds"))
n_boot <- 1000L
labels <- c("Q1 (low CH)","Q2","Q3","Q4 (high CH)")

# 66r4.1  Tabulate within each direction and keep equal CH values together
# Cut on the right edge of each bin. The tiny shift below the observed
# minimum includes it without splitting any ties at interior boundaries.
up <- peaks[mecp2_class == "MeCP2 Up" & is.finite(ecker_ch) & is.finite(ols_residual)]
down <- peaks[mecp2_class == "MeCP2 Down" & is.finite(ecker_ch) & is.finite(ols_residual)]
group_CH <- function(d,column) {
    x <- copy(d[is.finite(get(column))])
    limits <- quantile(x$ecker_ch,0:4 / 4)
    limits[1] <- limits[1] - 1e-10
    x[, quartile := cut(ecker_ch,breaks = limits,labels = FALSE)]
    x[, r := get(column)]
    stopifnot(!anyNA(x$quartile), min(table(x$quartile)) >= 5L)
    x
}
sets <- list("MeCP2-Up (OLS)" = group_CH(up,"ols_residual"),
             "MeCP2-Up (QR)" = group_CH(up,"qr_residual"),
             "MeCP2-Down (OLS)" = group_CH(down,"ols_residual"))
print(sets[[1]][, .(n = .N,low = min(ecker_ch),high = max(ecker_ch)),by = quartile])

# 66r4.2  Recover both tails of the continuity-corrected signed-rank test
# R 4.4 pnorm can round a finite near-zero tail to zero. Use the log tail,
# then exponentiate each one-sided probability before doubling. Preserve
# the tie correction and the earlier treatment of exact zeros.
signed_rank <- function(x) {
    x <- x[is.finite(x) & x != 0]
    n <- length(x)
    stopifnot(n >= 50L)
    ranked <- rank(abs(x))
    ties <- as.numeric(table(ranked))
    delta <- sum(ranked[x > 0]) - n * (n+1) / 4
    variance <- n * (n+1) * (2*n + 1) / 24 - sum(ties^3 - ties) / 48
    z <- (delta - .5 * sign(delta)) / sqrt(variance)
    p <- 2 * exp(pnorm(-abs(z),log.p = TRUE))
    stopifnot(abs(p - wilcox.test(x,mu = 0)$p.value) <= max(.Machine$double.xmin,p*1e-10))
    p
}

# Resample peaks within a quartile, resetting the seed for each
# comparison. These intervals describe the set of peaks, not new mice.
quartile_summary <- function(d,q) {
    x <- d[quartile == q]
    set.seed(42L + q)
    boot <- replicate(n_boot,median(sample(x$r,replace = TRUE)))
    ci <- quantile(boot,c(.025,.975),names = FALSE)
    row <- data.table(quartile = q,quartile_label = labels[q],n = nrow(x),
              ch_range = sprintf("%.6f - %.6f",min(x$ecker_ch),max(x$ecker_ch)),
              median_ch = median(x$ecker_ch),mean_residual = mean(x$r),median_residual = median(x$r),
              sd_residual = sd(x$r),ci_lo = ci[1],ci_hi = ci[2],
              wilcox_p_vs_zero = signed_rank(x$r))
    list(row = row,boot = boot)
}

# 66r4.3  Count ordered pairs favoring larger residuals at higher CH
# The Jonckheere–Terpstra statistic sums pairwise Mann–Whitney scores.
# Its historical large-sample normal approximation uses group sizes.
# Kruskal–Wallis tests for any difference regardless of ordering.
trend_tests <- function(x) {
    n <- nrow(x)
    groups <- as.numeric(table(x$quartile))
    J <- 0
    for (j in 2:4) {
        before <- x[quartile < j,r]
        current <- x[quartile == j,r]
        ranks <- rank(c(current,before),ties.method = "average")
        J <- J + sum(ranks[seq_along(current)]) - length(current) * (length(current) + 1) / 2
    }
    null_mean <- (n^2 - sum(groups^2)) / 4
    null_variance <- (n^2 * (2*n + 3) - sum(groups^2 * (2*groups + 3))) / 72
    z <- (J - null_mean) / sqrt(null_variance)
    kw <- kruskal.test(x$r,x$quartile)
    data.table(test = c("Jonckheere-Terpstra (increasing)","Jonckheere-Terpstra (decreasing)","Kruskal-Wallis"),
               statistic = c(J,J,unname(kw$statistic)), p_value = c(pnorm(z,lower.tail = FALSE),pnorm(z),kw$p.value),n = n)
}
trends <- rbindlist(lapply(sets,trend_tests),idcol = "group")
print(trends)
results <- lapply(sets,function(x) lapply(1:4,function(q) quartile_summary(x,q)))
quartiles <- rbindlist(lapply(results,function(groups) rbindlist(lapply(groups,"[[","row"))),idcol = "group")
quartiles[, residual_type := fifelse(group == "MeCP2-Up (QR)","Quantile Regression","OLS")]
print(quartiles)
write_precise(quartiles,file.path(out,"quartiles.tsv"))
write_precise(trends,file.path(out,"trends.tsv"))

# 66r4.4  Split reference CH and CG simultaneously at their own medians
# The two high groups include exact ties. This split uses gains alone.
joint <- copy(up[is.finite(ecker_cg)])
joint[, cg_group := fifelse(ecker_cg >= median(ecker_cg),"CG High","CG Low")]
joint[, ch_group := fifelse(ecker_ch >= median(ecker_ch),"CH High","CH Low")]
table <- joint[,.(n = .N, mean_residual = mean(ols_residual),median_residual = median(ols_residual),
           sd_residual = sd(ols_residual),wilcox_p_vs_zero = signed_rank(ols_residual),
           mean_ecker_cg = mean(ecker_cg),mean_ecker_ch = mean(ecker_ch)),by = .(cg_group,ch_group)]
print(table)
write_precise(table,file.path(out,"joint.tsv"))
saveRDS(list(sets = sets,joint = joint,quartiles = results),file.path(out,"strata.rds"))
cat("Saved the three sets of interval assignments and trend, location and joint tests in",out,"\n")
