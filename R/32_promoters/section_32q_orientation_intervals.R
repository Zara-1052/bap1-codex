# 32_promoters/section_32q_orientation_intervals.R
# Is the excess RNA association inside each gene sensitive to chromosome sampling?
# Unit  an eligible gene, resampling whole chromosomes with fixed original ranks
# Inputs  32m orientation_genes_10g.tsv.gz, the original decimal handoff
# Outputs  32_promoters/tables/{orientation_intervals.tsv,orientation_resampling.rds}
# Working directory  research/R. Rscript 32_promoters/section_32q_orientation_intervals.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/chromosome_intervals.R")
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "32_promoters/tables"
d <- as.data.table(tsv_decimal(file.path(out, "orientation_genes_10g.tsv.gz")))
draws <- interval_weights()
fields <- c("adult_lfc","inside_shift","outside_shift","ratio_shift")

# 32q.1  Use fixed ranks to avoid redefining ties on each resample ---------
# This is an approximation to reranking the sampled genes. The same
# chromosome multiplicities apply to the body and its upstream control.
orientation_intervals <- function(group) {
    chr <- as.integer(sub("^chr", "", group$chrom))
    fraction <- resampled_mean(group$mean_ratio > 0, rep(TRUE, nrow(group)), chr, draws)
    ranks <- apply(group[, ..fields], 2, rank, ties.method = "average")
    weighted_sum <- function(x) {
        result <- numeric(19)
        sums <- rowsum(x, chr)
        result[as.integer(rownames(sums))] <- sums[, 1]
        as.vector(draws %*% result)
    }
    n <- weighted_sum(rep(1, nrow(group)))
    rho <- function(name) {
        a <- ranks[, "adult_lfc"]
        b <- ranks[, name]
        cross <- weighted_sum(a * b) - weighted_sum(a) * weighted_sum(b) / n
        ss1 <- weighted_sum(a * a) - weighted_sum(a)^2 / n
        ss2 <- weighted_sum(b * b) - weighted_sum(b)^2 / n
        cross / sqrt(ss1 * ss2)
    }
    inside <- rho("inside_shift")
    upstream <- rho("outside_shift")
    ratio <- rho("ratio_shift")
    stopifnot(abs(ratio[1] - cor(group$adult_lfc, group$ratio_shift, method = "spearman")) < 1e-12)
    list(fraction_above_zero = fraction, body = inside, upstream = upstream,
         body_minus_upstream = inside - upstream, ratio = ratio)
}

# 32q.2  Contrast all promoters with the cleaner mirror tests --------------
groups <- split(d, d$definition)
series <- lapply(groups, orientation_intervals)
summary <- rbindlist(lapply(names(groups), function(name) {
    z <- rbindlist(lapply(series[[name]], interval), idcol = "measure")
    setnames(z, c("mean","low","high"), c("estimate","lo","hi"))
    cbind(data.table(subset = name, n = nrow(groups[[name]])), z)
}))
print(summary[measure == "body_minus_upstream"])
write_precise(summary, file.path(out, "orientation_intervals.tsv"))
saveRDS(list(draws = draws, series = series), file.path(out, "orientation_resampling.rds"))
cat("Saved 5000 chromosome resamples and fixed-rank contrasts in", out, "\n")
