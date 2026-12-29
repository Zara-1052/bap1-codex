# 34_regional/section_34v3_event_prevalence.R
# How often do effects exceed one percentage point in the four corners?
# Unit  a measured bin in either an extreme third or an extreme fifth
# Input  34v1 regional context table
# Outputs  34_regional/tables/k36_unadjusted{.tsv,_groups.tsv,_draws.rds}
# Working directory  research/R. Rscript 34_regional/section_34v3_event_prevalence.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/mark_context.R")
source("32_promoters/chromosome_intervals.R")
out <- "34_regional/tables"
d <- raw_context(out)
endpoints <- c("adult_total_response","all_CAC_diff","all_CC_diff","adult_gst_response",
               "adult_mc_response","adult_hmc_response")
chromosome <- as.integer(sub("^chr","",d$chrom))
draws <- interval_weights()
saveRDS(draws,file.path(out,"k36_unadjusted_draws.rds"))

# 34v3.1  Compare frequencies using the same eligible sites as the means --
# The threshold is strictly above one percentage point for DNA or
# one percentile point for GST. Resample whole chromosomes, omitting a
# resample only if it contains no observed bins of the required group.
rates <- differences <- list()
for (nq in c(5L,3L)) {
    k <- quantile_bins(d[[k36_level]],nq,FALSE)
    u <- quantile_bins(d[[ub_change]],nq,FALSE)
    groups <- gene_corners(k,u,nq)
    for (endpoint in endpoints) {
        y <- d[[endpoint]]
        by_arm <- list()
        for (i in 1:4) {
            use <- groups[[i]] & is.finite(y)
            level <- resampled_mean(y,use,chromosome,draws)
            gain <- resampled_mean(y > 1,use,chromosome,draws)
            by_arm[[i]] <- level
            bounds <- interval(level)
            frequency <- interval(gain)
            rates[[paste(nq,endpoint,i)]] <- data.table(n_quantiles = nq,group = i - 1L,
                label = names(groups)[i],outcome = endpoint,n = sum(use),gain_1 = sum(y[use] > 1),
                mean = bounds$mean,lo = bounds$low,hi = bounds$high,n_boot = bounds$n_boot,
                gain_fraction = frequency$mean,gain_lo = frequency$low,gain_hi = frequency$high,gain_nboot = frequency$n_boot)
        }
        combined <- interval(by_arm[[1]] - by_arm[[2]] - by_arm[[3]] + by_arm[[4]])
        setnames(combined,"mean","value")
        differences[[paste(nq,endpoint)]] <- cbind(n_quantiles = nq,outcome = endpoint,combined)
    }
}
table <- rbindlist(rates)
print(table[outcome %in% c("adult_total_response","all_CAC_diff") & n_quantiles == 5L,
          .(label,outcome,n,gain_1,gain_fraction,gain_lo,gain_hi)])
write_precise(table,file.path(out,"k36_unadjusted_groups.tsv"))
write_precise(rbindlist(differences),file.path(out,"k36_unadjusted.tsv"))
cat("Saved mean and prevalence comparisons in",out,"\n")
