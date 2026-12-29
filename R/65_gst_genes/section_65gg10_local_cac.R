# 65_gst_genes/section_65gg10_local_cac.R
# At GST gains assigned to the 359 candidate genes, does modified CAC also increase?
# Unit    A February GST interval or a symbol with any observed CAC increase.
# Inputs  66q1 original peak annotations, 65gg07 candidates and 66l4 pooled profiles.
# Outputs 65_gst_genes/tables/GST_peak_annotation_denominators.tsv,
#         GST_no_mC_candidate_gain_peaks_CAC.tsv.gz and GST_no_mC_candidate_CAC_summary.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg10_local_cac.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
p <- gst_input()
candidates <- query_genes("candidate_records.tsv")
noncg <- as.data.frame(readRDS(file.path(assay_tables,"GST401_inputs.rds")))

# 1. The fraction of gains lying in introns differs from the chance
# of a gain among tested intronic intervals. Keep both denominators.
p <- p %>% mutate(feature=case_when(
       startsWith(annotation,"Promoter") ~ "Promoter",
       grepl("^(Exon|5' UTR|3' UTR)",annotation) ~ "Exon/UTR",
       startsWith(annotation,"Intron") ~ "Intron",
       startsWith(annotation,"Downstream") ~ "Downstream",
       startsWith(annotation,"Distal Intergenic") ~ "Distal Intergenic",TRUE ~ "Other"),
       status=case_when(FDR<threshold & Fold>0 ~ "up",FDR<threshold & Fold<0 ~ "down",
                        TRUE ~ "below_threshold"))
context <- p %>% group_by(feature) %>%
  summarise(below_threshold=sum(status=="below_threshold"),down=sum(status=="down"),
            up=sum(status=="up"),total=n(),.groups="drop") %>%
  mutate(fraction_tested=total/sum(total),up_rate=up/total,down_rate=down/total,
         fraction_of_gains=up/sum(up),fraction_of_losses=down/sum(down))
print(context)
write_precise(context,file.path(gene_out,"GST_peak_annotation_denominators.tsv"))

# 2. Follow every gain assigned to a candidate, even when a different
# peak was nearest to its transcription start. Restore the inclusive
# left endpoint for the BED join. The non-CG table excludes Cre and
# nonautosomal windows. Missing CAC estimates stay missing.
selected <- p %>% filter(status=="up",SYMBOL %in% candidates$name) %>%
  transmute(SYMBOL,chr=seqnames,start=start-1L,end,Fold_archive=Fold,input_row)
changes <- noncg %>% select(chr,start,end,Fold_noncg=Fold,group,CAC_delta,CA_delta,
                            adult_mCG_diff,adult_hCG_diff,overlap_K119ub,CAC_n,n_CAC)
sites <- left_join(selected,changes,by=c("chr","start","end"),relationship="one-to-one")
matched <- filter(sites,is.finite(Fold_noncg))
stopifnot(all(matched$group=="up"),all(abs(matched$Fold_archive-matched$Fold_noncg)<1e-6))
print(head(filter(sites,!is.finite(Fold_noncg))))
print(head(filter(sites,CAC_delta<=0)))
write_precise(sites,file.path(gene_out,"GST_no_mC_candidate_gain_peaks_CAC.tsv.gz"))

# 3. The unit of inference changes if one symbol has several reported
# gains. Count peaks and symbols separately. The pooled differences
# are mutant minus control in percentage points.
summarize_cac <- function(d,label) {
  available <- filter(d,is.finite(CAC_delta))
  data.frame(population=label,n_peaks=nrow(d),n_candidate_symbols=n_distinct(d$SYMBOL),
    n_peaks_with_CAC=nrow(available),n_symbols_with_CAC=n_distinct(available$SYMBOL),
    positive_CAC=sum(available$CAC_delta>0),CAC_delta_gt5pp=sum(available$CAC_delta>5),
    mean_CAC_delta_pp=mean(available$CAC_delta),median_CAC_delta_pp=median(available$CAC_delta),
    symbols_with_any_CAC_gain=n_distinct(available$SYMBOL[available$CAC_delta>0]))
}
summary <- bind_rows(summarize_cac(sites,"all_assigned_gain_peaks"),
                     summarize_cac(matched,"available_noncg_autosomal_noncre"))
print(summary)
write_precise(summary,file.path(gene_out,"GST_no_mC_candidate_CAC_summary.tsv"))
cat("Saved peak categories and",nrow(sites),"assigned gains in",gene_out,"\n")
