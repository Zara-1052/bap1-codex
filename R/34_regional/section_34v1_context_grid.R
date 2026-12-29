# 34_regional/section_34v1_context_grid.R
# Where can the deep EM tracks independently measure a regional DNA change?
# Unit  one 25 kb bin, with separate denominators for each sequence context
# Inputs  34t1 measurements, 34r1 data and 34n2 pilots
# Outputs  34_regional/tables/context25.rds, k36_minimal.tsv.gz and k36_support.tsv
# Working directory  research/R. Rscript 34_regional/section_34v1_context_grid.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/mark_context.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
pilot <- readRDS(file.path(out,"pilot_tests.rds"))
directory <- file.path(out,"deep")
minimum <- 50L
for (field in bed_keys) stopifnot(all(d[[field]] == pilot[[field]]))
fields <- c(joint_outcomes[3:5],"emseq_CC","wgbs_CC","emseq_CTC","wgbs_CTC","emseq_CA","wgbs_CA")
d[, (fields) := pilot[, ..fields]]
source_bins <- rbindlist(lapply(autosomes,function(ch) readRDS(file.path(directory,paste0(ch,".rds")))))
keys <- c("chrom","start")
stopifnot(!anyDuplicated(source_bins,by = keys),!anyDuplicated(d,by = keys))
deep <- source_bins[d[, ..keys],on = keys]
stopifnot(!anyNA(deep),nrow(deep) == nrow(d))

# 34v1.1  Distinguish reference context, coverage and protection -----------
# The group sums are sums of measured fractions at common positions.
# Dividing by the shared count estimates the mean per site. Ineligible
# responses remain missing, including bins with no sites of a given type.
support <- list()
for (restriction in c("all","far")) for (context in deep_contexts) {
    prefix <- paste(restriction,context,sep = "_")
    count <- deep[[paste0(prefix,"_n")]]
    control <- deep[[paste0(prefix,"_ctrl")]]
    mutant <- deep[[paste0(prefix,"_mut")]]
    available <- deep[[paste0(prefix,"_coord_n")]]
    stopifnot(all(count <= available))
    denominator <- ifelse(count >= minimum,count,NA_real_)
    output_fields <- paste(prefix,c("n","diff","base","mean"),sep = "_")
    d[, (output_fields) := .(count,100 * (mutant - control)/denominator,100 * control/denominator,
                        50 * (mutant + control)/denominator)]
    support[[prefix]] <- data.table(restriction,context,reference_sites = sum(available),shared_sites = sum(count),
        eligible_sites = sum(count[count >= minimum]),eligible = sum(count >= minimum),excluded = sum(count < minimum))
}
print(rbindlist(support))
fwrite(rbindlist(support),file.path(out,"k36_support.tsv"),sep = "\t")

# 34v1.2  Add sequence composition without using the DNA effects ----------
# Reference counts enter as log(1 + count), distinct from observed
# proportions. Keep the genome-wide and off-peak values in one table.
d[, gc_frac := deep$gc_bp / 25000]
d[, cac_number := rna_log1p(deep$all_CAC_coord_n)]
d[, cac_coverage := deep$all_CAC_n / deep$all_CAC_coord_n]
d[, ca_number := rna_log1p(deep$all_CAC_coord_n + deep$all_other_CA_coord_n)]
d[, cc_number := rna_log1p(deep$all_CC_coord_n)]
d[, ctc_number := rna_log1p(deep$all_CTC_coord_n)]
stopifnot(all(is.finite(as.matrix(d[, ..context_fields]))))
compact <- d[, .(chrom,start,all_CAC_n,all_CAC_base,all_CAC_diff,far_CAC_n,far_CAC_diff,all_CC_diff,
      all_CTC_diff,all_other_CA_diff,all_other_CT_diff,adult_change,adult_ub_response,
      adult_k36me2_response,adult_k36me2_meanrank,adult_k36me2_baseline,adult_total_response,adult_fraction_response)]
print(compact[which.min(all_CAC_n)])
write_precise(compact,file.path(out,"k36_minimal.tsv.gz"))
saveRDS(d,file.path(out,"context25.rds"))
cat("Saved all context-specific measurements in",out,"\n")
