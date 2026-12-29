# 66_noncg/section_66t5_GST_any_peak.R
# Which genes underlie the Fisher annotation in the earlier GST violin?
# Unit  a symbol with a reportable H2AK119ub change
# Inputs  66t2 set of GST gains with nonsignificant 5mCG, 66t1 merged signals
# Outputs  66_noncg/tables/legacy86/{Fisher_genes.tsv.gz,any_peak.tsv,
#          tests_67.tsv,cohort_sensitivity.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66t5_GST_any_peak.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
x <- readRDS(file.path(out,"gst_assignment.rds"))
signal <- x$matrix
selected <- x$selected
unmatched <- selected[!signal,on = "gene"]
print(unmatched)
measured <- signal[is.finite(gb_log2fc)]
chosen <- measured[any_gain_without_mc == TRUE]
other <- measured[any_gain_without_mc == FALSE]
cat(nrow(chosen),"of",nrow(selected),"selected genes have finite H2AK119ub change\n")
print(chosen[, .N,by = .(weighted_status,full_status)])
write_precise(measured[,.(gene,gb_log2fc,gb_signal_class,any_gain_without_mc,tested_mc,available,
          restricted,weighted_status,full_status,mecp2_nearest_fold,mecp2_nearest_fdr)],file.path(out,"Fisher_genes.tsv.gz"))

# 66t5.1  Use the any-gain condition upstream of the Fisher test
# The archived reference group includes untested genes. A finite signal
# in this panel can have support above the offset in just one genotype.
test_gain <- function(d,flag) {
    focal <- d$gb_log2fc[flag]
    reference <- d$gb_log2fc[!flag]
    z <- rbind(focal = c(sum(focal > 0),sum(focal <= 0)),other = c(sum(reference > 0),sum(reference <= 0)))
    test <- fisher.test(z,alternative = "greater")
    data.table(n_our = length(focal),n_rest = length(reference),gain = z[1,1],gain_rest = z[2,1],
          our_pct_gained = 100*mean(focal > 0),rest_pct_gained = 100*mean(reference > 0),
          odds = unname(test$estimate),p = test$p.value)
}
all_test <- test_gain(measured,measured$any_gain_without_mc)
print(all_test)
write_precise(all_test,file.path(out,"any_peak.tsv"))

# 66t5.2  Compare the distribution with a one-sided rank test
# The source scatter used a rounded nearest-peak Fold, even though
# another peak could be responsible for selecting the gene.
rank <- wilcox.test(chosen$gb_log2fc,other$gb_log2fc,alternative = "greater")
nearest <- selected[match(chosen$gene,gene),mecp2_nearest_fold]
rho <- cor.test(nearest,chosen$gb_log2fc,method = "spearman",exact = FALSE)
stats <- data.table(test = c("Mann-Whitney (K119ub log2FC, our vs rest)","Fisher (K119ub gained, our vs rest)",
                 "Spearman (MeCP2 fold vs K119ub log2FC)"),
       statistic = c(sprintf("U = %.0f",rank$statistic),sprintf("OR = %.2f",all_test$odds),
                     sprintf("rho = %.3f",rho$estimate)),
       p_value = c(rank$p.value,all_test$p,rho$p.value),
       n_our = nrow(chosen),n_rest = c(nrow(other),nrow(other),NA_integer_),
       our_median = c(median(chosen$gb_log2fc),NA,NA),rest_median = c(median(other$gb_log2fc),NA,NA),
       our_pct_gained = c(NA,all_test$our_pct_gained,NA),rest_pct_gained = c(NA,all_test$rest_pct_gained,NA))
print(stats)
write_precise(stats,file.path(out,"tests_67.tsv"))

# 66t5.3  Hold the test statistic fixed and vary the population explicitly
# The first line alone is the annotation. The actual violin groups and
# the wider range of jointly tested genes give different comparisons.
both <- measured[tested_mc & available]
sensitivity <- rbindlist(list(annotation = all_test,
      jointly_tested_only = test_gain(both,both$any_gain_without_mc),
      violin_gain_vs_other = test_gain(measured,measured$weighted_status == "MeCP2 Up"),
      nearest_weighted_tested = test_gain(both,both$full_status == "MeCP2 Up")),idcol = "definition")
print(sensitivity)
write_precise(sensitivity,file.path(out,"cohort_sensitivity.tsv"))
cat("Saved the identities and distinct Fisher populations in",out,"\n")
