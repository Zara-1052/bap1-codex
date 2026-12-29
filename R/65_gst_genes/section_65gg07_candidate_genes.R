# 65_gst_genes/section_65gg07_candidate_genes.R
# Does the historical candidate list require low control 5mCG or only a nonsignificant change?
# Unit    One assigned symbol, then one finite H2AK119ub gene-body estimate.
# Inputs  65gg03–05 assignments and mC representatives, 66t2 candidate export,
#         66t3 DNA measurements and histone peaks.
# Outputs 65_gst_genes/tables/GST_no_mC_{legacy_candidates.tsv.gz,K119ub_OR.tsv},
#         candidate_masks.tsv.gz, candidate_summary.tsv, candidate_records.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg07_candidate_genes.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
earlier <- file.path(assay_tables,"legacy86")
measured <- query_genes("GST_gene_classes.tsv.gz")
genes <- query_genes("assigned_genes.tsv.gz")
mc <- query_genes("GST_gene_cache_missing.tsv.gz")
listed <- read_gst("eligible_CH.tsv.gz",earlier)
methyl <- read_gst("marks.tsv.gz",earlier)

# 1. A gene needs an assigned gain somewhere. The closest peak can
# have no measured gain or even a significant loss. Select independently
# of the stored candidate export and keep the exact mC interval.
eligible <- inner_join(mc,genes,by=c("gene"="SYMBOL"),relationship="one-to-one")
selected <- filter(eligible,dmr_qvalue>=threshold,num_up>0)
missing <- anti_join(listed,selected,by="gene")
additional <- anti_join(selected,listed,by="gene")
if (nrow(missing)+nrow(additional)) {
  print(head(missing))
  print(head(additional))
  stop("The export and the reconstructed candidates differ")
}
records <- selected %>% select(name=gene,chrom=chr,start,end)
write_precise(records,file.path(gene_out,"candidate_records.tsv"))
detail <- listed %>%
  inner_join(methyl %>% select(gene,mc_ctrl,mc_diff,mc_q,hmc_ctrl,hmc_diff,hmc_q),
             by="gene",relationship="one-to-one",suffix=c("_listed","")) %>%
  inner_join(genes %>% select(SYMBOL,num_up,num_down,num_peaks,nearest_fold,nearest_fdr),
             by=c("gene"="SYMBOL"),relationship="one-to-one")
stopifnot(nrow(detail)==nrow(listed),!anyDuplicated(detail$gene))
print(filter(detail,nearest_fdr<threshold,nearest_fold<0))
summary <- detail %>%
  summarise(n=n(),hmc_significant=sum(hmc_q<threshold),nearest_gain=sum(nearest_fdr<threshold & nearest_fold>0),
       nearest_loss=sum(nearest_fdr<threshold & nearest_fold<0),
       median_mc_ctrl=median(mc_ctrl),lowest_mc_ctrl=min(mc_ctrl),highest_mc_ctrl=max(mc_ctrl),
       mc_abs_gt_1pp=sum(abs(mc_diff)>.01),hmc_abs_gt_1pp=sum(abs(hmc_diff)>.01))
print(summary)
write_precise(detail,file.path(gene_out,"GST_no_mC_legacy_candidates.tsv.gz"))
write_precise(summary,file.path(gene_out,"candidate_summary.tsv"))

# 2. A positive relative H2AK119ub estimate need not be significant.
# Require a finite body comparison here. The narrower quantitative
# filter in 65gg04 applies to the original profile plot only.
masks <- measured %>% transmute(gene,gb_log2fc,
   listed=gene %in% listed$gene,
   tested=!is.na(num_peaks) & !is.na(mc_q),
   below_m=tested & mc_q>=threshold,
   below_both=below_m & !is.na(hmc_q) & hmc_q>=threshold,
   any_gain=!is.na(num_up) & num_up>0,
   usable=is.finite(gb_log2fc))
print(with(masks,table(listed,usable,below_m)))
write_precise(masks,file.path(gene_out,"candidate_masks.tsv.gz"))
test <- function(definition,in_population,in_list) {
  a <- masks$gb_log2fc[masks$usable & in_population & in_list]
  b <- masks$gb_log2fc[masks$usable & in_population & !in_list]
  stopifnot(all(is.finite(a)),all(is.finite(b)))
  odds <- gst_odds(sum(a>0),sum(a<=0),sum(b>0),sum(b<=0))
  data.frame(definition,n_1=length(a),positive_1=sum(a>0),median_1=median(a),
             n_2=length(b),positive_2=sum(b>0),median_2=median(b),odds)
}
all_genes <- test("legacy_list_vs_all_K119ub",TRUE,masks$listed)
print(all_genes)

# 3. Retain the comparison group at the same mC gate as the cases,
# then additionally require a nonsignificant 5hmCG test in both groups.
odds <- with(masks,bind_rows(all_genes,
    test("legacy_list_vs_DMR_and_GST_tested",tested,listed),
    test("legacy_list_vs_GST_tested_mC_below_q",below_m,listed),
    test("legacy_list_if_both_CG_below_q_vs_GST_tested_same",below_both,listed),
    test("all_original_GST_tested_mC_below_q_any_gain",below_m,any_gain)))
print(odds)
write_precise(odds,file.path(gene_out,"GST_no_mC_K119ub_OR.tsv"))
cat("Saved",nrow(detail),"candidate genes and five comparisons in",gene_out,"\n")
