# 65_gst_genes/section_65gg12_emseq_subset.R
# Does the newer EM-seq gene list test the same absence of modification?
# Unit    One gene with GST and mCH tests, conditional on the chosen H2AK119ub readout.
# Inputs  Laboratory 60_02 gene measurements and 66t3 adult CG tests.
# Outputs 65_gst_genes/tables/emseq_60_02_{denominator_sensitivity.tsv,
#         focal_summary.tsv,members.tsv.gz,focal.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg12_emseq_subset.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
em_dir <- file.path(repositories,"emseq-repo/results/sections/60_mecp2")
assay <- read_gst("60_02_gene_universe.tsv",em_dir)
cg <- read_gst("marks.tsv.gz",file.path(assay_tables,"legacy86"))
stopifnot(!anyDuplicated(assay$gene_name))
print(with(assay,table(group,mch_sig,mecp2_direction)))

# 1. The focal category has a significant GST change but lacks a
# significant mCH change. Keep gains and losses separate. An H2AK119ub
# body estimate above zero and an FDR-supported peak gain differ.
assay <- assay %>% mutate(focal=mecp2_sig & !mch_sig,
    k119_signal=k119ub_gb_log2fc>0,
    k119_peak=ifelse(is.na(k119ub_fdr) | is.na(k119ub_fold),NA,
                    k119ub_fdr<threshold & k119ub_fold>0))
stopifnot(all(assay$focal==(assay$group=="MeCP2_only")))
focal <- assay %>% filter(focal) %>%
  left_join(cg %>% select(gene,mc_ctrl,mc_diff,mc_q,hmc_ctrl,hmc_diff,hmc_q),
            by=c("gene_name"="gene"),relationship="one-to-one")
summary <- focal %>% summarise(focal_N=n(),mCH_median_control_from_universe=median(mch_ctrl),
   mCH_point_abs_gt1pp=sum(abs(mch_diff)>.01),GST_gain=sum(mecp2_direction=="Gained"),
   GST_loss=sum(mecp2_direction=="Lost"),legacy_CG_available=sum(!is.na(mc_q)),
   legacy_CG_5mC_sig=sum(mc_q<threshold,na.rm=TRUE),
   legacy_CG_5hmC_sig=sum(hmc_q<threshold,na.rm=TRUE),
   legacy_any_CG_sig=sum(mc_q<threshold | hmc_q<threshold,na.rm=TRUE))
print(summary)
write_precise(focal,file.path(gene_out,"emseq_60_02_focal.tsv"))
write_precise(summary,file.path(gene_out,"emseq_60_02_focal_summary.tsv"))

# 2. The first background excluded genes changing only in mCH. The
# final three restrict both arms to the same negative mCH decision.
# For a directional comparison, remove the opposite GST direction.
populations <- with(assay,list(
    published_three_groups=group!="mCH_only",all_GST_and_mCH_tested=!is.na(gene_name),
    mCH_below_q_only=!mch_sig,
    mCH_below_q_GST_gain_only=!mch_sig & mecp2_direction!="Lost",
    mCH_below_q_GST_loss_only=!mch_sig & mecp2_direction!="Gained"))
estimates <- members <- list()
for (population in names(populations)) for (quantity in c("k119_signal","k119_peak")) {
  keep <- populations[[population]] & !is.na(assay[[quantity]])
  stopifnot(!anyNA(keep))
  selected <- assay$focal[keep]
  positive <- assay[[quantity]][keep]
  a <- sum(selected & positive)
  b <- sum(selected & !positive)
  c <- sum(!selected & positive)
  d <- sum(!selected & !positive)
  odds <- gst_odds(a,b,c,d)
  tag <- paste(population,quantity)
  estimates[[tag]] <- data.frame(population,quantity,focal_positive=a,focal_total=a+b,
       background_positive=c,background_total=c+d,odds)
  members[[tag]] <- data.frame(population,quantity,gene_name=assay$gene_name[keep],
                                focal=selected,positive)
}
results <- bind_rows(estimates)
print(results)
write_precise(results,file.path(gene_out,"emseq_60_02_denominator_sensitivity.tsv"))
write_precise(bind_rows(members),file.path(gene_out,"emseq_60_02_members.tsv.gz"))
cat("Saved",nrow(focal),"focal genes and ten matched populations in",gene_out,"\n")
