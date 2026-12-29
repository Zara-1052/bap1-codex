# 65_gst_genes/section_65gg04_gene_profiles.R
# How did the earlier 5mCG eligibility gate change the measured H2AK119ub profile?
# Unit    A gene in the adult knownGene table or a group with a measured mark.
# Inputs  66t4 historical gene matrix and 65gg03 all assigned GST genes.
# Outputs 65_gst_genes/tables/GST_{gene_classes.tsv.gz,sign_mismatches.tsv,
#         class_crosswalk.tsv,weighting_sensitivity.tsv,profile_revisions.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg04_gene_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
source_gene <- file.path(assay_tables,"legacy86")
legacy <- read_gst("gene_matrix.tsv.gz",source_gene)
assigned <- query_genes("assigned_genes.tsv.gz")
marks <- c("gb_log2fc","k119ub_fold","mc_diff","hmc_diff","k27ac_fold","k27me3_fold")
definitions <- c("legacy_classes","profile_classes_missing_separate",
                 "nearest_from_legacy_population","classes_nearest","classes_any")

# 1. Reconstruct the fields passed to section 59. The earlier filter
# removed GST values for genes whose 5mCG test did not pass. Recover
# missing assignments by joining the complete GST lookup on symbol.
master <- legacy %>%
  transmute(gene,chr,start,end,gb_ctrl_signal,gb_mut_signal,gb_log2fc,gb_signal_class,
            mecp2_mean_fold,mecp2_nearest_fdr=selected_fdr,
            mecp2_n_peaks=ifelse(restricted,mecp2_n_peaks,NA_integer_),
            mc_ctrl,mc_mut,mc_diff,mc_q,mc_sig,hmc_ctrl,hmc_mut,hmc_diff,hmc_q,hmc_sig,
            chromatin_state,k27ac_fold,k27ac_fdr,k27me3_fold,k27me3_fdr,k119ub_fold,k119ub_fdr)
outside <- anti_join(assigned,master,by=c("SYMBOL"="gene"))
all <- left_join(master,assigned,by=c("gene"="SYMBOL"),relationship="one-to-one")
print(with(all,table(legacy_missing=is.na(mecp2_nearest_fdr),assigned=!is.na(num_peaks))))
cat(nrow(outside),"GST symbols outside the H2AK119ub universe\n")

# 2. Vary one decision at a time. The first two groups share a
# weighted sign with the nearest FDR. The third keeps the same genes
# but uses that FDR with its own sign. Finally remove the 5mCG gate.
all <- all %>%
  mutate(legacy_classes=case_when(
            mecp2_nearest_fdr<threshold & mecp2_mean_fold>0 ~ "up_only",
            mecp2_nearest_fdr<threshold & mecp2_mean_fold<0 ~ "down_only",
            TRUE ~ "below_threshold_or_missing"),
         profile_classes_missing_separate=ifelse(is.na(mecp2_nearest_fdr),"legacy_missing",legacy_classes),
         classes_any=coalesce(classes_any,"no_annotated_peak"),
         classes_nearest=coalesce(classes_nearest,"no_annotated_peak"),
         nearest_from_legacy_population=ifelse(is.na(mecp2_nearest_fdr),"legacy_missing",classes_nearest))
disagree <- filter(all,mecp2_nearest_fdr<threshold,mecp2_mean_fold*nearest_fold<0)
print(disagree %>% select(gene,nearest_fold,nearest_fdr,mecp2_mean_fold,classes_any))
cross <- all %>% count(legacy_classes,cached=!is.na(mecp2_nearest_fdr),classes_any,classes_nearest)
stopifnot(sum(cross$n)==nrow(master))
write_precise(all,file.path(gene_out,"GST_gene_classes.tsv.gz"))
write_precise(disagree,file.path(gene_out,"GST_sign_mismatches.tsv"))
write_precise(cross,file.path(gene_out,"GST_class_crosswalk.tsv"))

# 3. Keep genes with a positive sum of log weights for the historical
# weighting sensitivity. Two original symbols had no such peak.
usable <- filter(all,is.finite(mecp2_mean_fold),is.finite(weighted_log_fold))
stopifnot(max(abs(usable$mecp2_mean_fold-usable$weighted_log_fold))<1e-10)
sensitivity <- bind_rows(lapply(c("weighted_linear_fold","peak_aggregate_log_ratio","mean_fold"),
    function(comparison) {
      x <- usable$mecp2_mean_fold
      y <- usable[[comparison]]
      data.frame(comparison,n=length(x),spearman=cor(x,y,method="spearman"),
                 sign_disagreement=sum(x*y<0))
    }))
print(sensitivity)
write_precise(sensitivity,file.path(gene_out,"GST_weighting_sensitivity.tsv"))

# 4. Report measured counts for each mark. For the BigWig fold, require
# quantifiable signal in both genotypes. DNA effects are fractions and
# changes in chromatin are log2 ratios.
profile <- function(definition,mark) {
  classes <- all[[definition]]
  measured <- all[[mark]]
  if (mark=="gb_log2fc") measured[all$gb_signal_class!="quantifiable"] <- NA
  bind_rows(lapply(sort(unique(classes),method="radix"),function(label) {
    x <- measured[classes==label]
    keep <- x[is.finite(x)]
    if (!length(keep)) return(NULL)
    data.frame(definition,GST_class=label,mark,n_group=length(x),n_mark=length(keep),
          mean=mean(keep),median=median(keep),positive_n=sum(keep>0),negative_n=sum(keep<0))
  }))
}
print(profile("classes_nearest","gb_log2fc"))
profiles <- bind_rows(lapply(definitions,function(which)
    bind_rows(lapply(marks,function(mark) profile(which,mark)))))
write_precise(profiles,file.path(gene_out,"GST_profile_revisions.tsv"))
cat("Saved",nrow(profiles),"mark profiles and",nrow(all),"gene labels in",gene_out,"\n")
