# 34_regional/section_34w1_pc1_in_context.R
# Among bins with high H3K36me2 and a high H2AK119ub shift, what separates the DNA outcomes?
# Unit  a 25 kb bin in one of 125 combinations of global fifths
# Inputs  34v1 regional DNA, RNA and chromatin context
# Outputs  34_regional/tables/k36_{correlations.tsv,three.tsv,prevalence.tsv,
#          three_groups.tsv.gz,correlation_support.tsv}
# Working directory  research/R. Rscript 34_regional/section_34w1_pc1_in_context.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/mark_context.R")
out <- "34_regional/tables"
d <- raw_context(out)
d[full_n < 10L,full_total := NA_real_]
signals <- c(ub_change,pc_change,k36_change,k36_level,ub_level,
    "adult_gst_response","adult_ub_logdiff","adult_k36me2_logmean","adult_meanpc","adult_ctrl",
    "adult_ac_response","adult_me3_response","adult_atac_response","P12_total_response",
    "P12_fraction_response","P13_change","cov_mean","cov_change","adult_total_baseline",
    "adult_fraction_baseline","all_CAC_base","all_CAC_diff","all_CC_diff","all_CTC_diff",
    "all_other_CA_diff","emseq_CAC","wgbs_CAC","wgc_delta_pool","full_total","far_CAC_diff",context_dna)
outcomes <- c(context_dna,"all_CAC_diff","adult_gst_response","full_total","far_CAC_diff")

# 34w1.1  Are changes as strongly correlated as pooled chromatin levels? --
# Rank each pair over its own jointly measured bins. Store every
# denominator so the 34-by-34 association matrix is interpretable.
values <- as.matrix(d[, ..signals])
correlation <- cor(values,method = "spearman",use = "pairwise.complete.obs")
counts <- crossprod(is.finite(values))
print(correlation[c(ub_level,k36_level,ub_change,k36_change),c(ub_level,k36_level,ub_change,k36_change)])
write_precise(cbind(measure = signals,as.data.table(correlation)),file.path(out,"k36_correlations.tsv"))
write_precise(cbind(measure = signals,as.data.table(counts)),file.path(out,"k36_correlation_support.tsv"))

# 34w1.2  Keep the same PC1 fifths in every H2AK119ub and H3K36 group -----
# The first question arose from the high-high subset in 34v2. Ranking
# PC1 across all eligible bins makes its extremes comparable between
# histone groups. Do not rerank inside each of the 25 groups.
d[, k := quantile_bins(adult_k36me2_meanrank,5L,FALSE)]
d[, u := quantile_bins(adult_ub_response,5L,FALSE)]
d[, p := quantile_bins(adult_change,5L,FALSE)]
fwrite(d[, .(chrom,start,end,k,u,p)],file.path(out,"k36_three_groups.tsv.gz"),sep = "\t")
summary <- d[, c(lapply(.SD,mean,na.rm = TRUE),list(bins = .N)),by = .(k,u,p),.SDcols = signals]
setorder(summary,k,u,p)
print(summary[k == 5L & u == 5L, .(p,bins,adult_mc_response,adult_hmc_response,
                     adult_total_response,all_CAC_diff,adult_gst_response,cov_change)])
stopifnot(nrow(summary) == 125L,sum(summary$bins) == nrow(d))
write_precise(summary,file.path(out,"k36_three.tsv"))

# 34w1.3  Does a mean reflect a common response or a few strong bins? -----
# Positive means above zero. 'Gain' and 'loss' require more than one
# percentage point for DNA or more than one rank point for GST.
prevalence <- lapply(outcomes,function(name) {
    x <- d[, .(k,u,p,value = get(name))]
    tab <- x[is.finite(value), .(n = .N,mean = mean(value),median = median(value),
        q25 = quantile(value,.25,names = FALSE),q75 = quantile(value,.75,names = FALSE),
        n_pos = sum(value > 0),n_gain_1 = sum(value > 1),n_loss_1 = sum(value < -1)),by = .(k,u,p)]
    cbind(outcome = name,tab)
})
table <- rbindlist(prevalence)
setorder(table,k,u,p,outcome)
print(table[k == 5L & u == 5L & outcome == "adult_hmc_response"])
write_precise(table,file.path(out,"k36_prevalence.tsv"))
cat("Saved the joint PC1 grid and distributions in",out,"\n")
