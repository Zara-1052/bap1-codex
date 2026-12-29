# 65_gst_young/section_65gy13_selected_peaks.R
# How large are the early GST effects at peaks chosen for adult changes?
# Unit    A library's log2 share of q15 insert assignments in a selected peak set.
# Inputs  65ga02 depths, 65ga08 counts, 65gy01 windows and 65gy03 DESeq2 fits.
# Outputs 65_gst_young/tables/ adult_peak_sets.rds, peak_shares.rds, effects_aggregate.tsv,
#         effects_relabels.tsv.gz, effects_omissions.tsv.gz and interaction_aggregate.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy13_selected_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
source("65_gst_young/library_contrasts.R")
d <- read_gst("library_size.tsv")
x <- gst_counts("adult","q15")
adult <- gst_region("adult")
stopifnot(identical(colnames(x),d$track),nrow(x)==nrow(adult))
rownames(x) <- adult$rid

# 1. July and September both contributed to the August table. When
# only September selects a peak, July and April remain independent of
# that selection. Preserve any region dropped by the count filter.
september <- age_fit("adult","a250917_5v5")$table
peaks <- adult %>% left_join(september %>% dplyr::select(rid,ho_padj=padj,ho_lfc=lfc),
                               by="rid",relationship="one-to-one") %>%
   mutate(tested_september=!is.na(ho_padj),ho_padj=coalesce(ho_padj,1),
     lab_up=FDR<threshold & Fold>0,lab_down=FDR<threshold & Fold<0,
     lab_ns=FDR>.5,ho_up=ho_padj<threshold & ho_lfc>0,ho_down=ho_padj<threshold & ho_lfc<0)
stopifnot(identical(peaks$rid,rownames(x)))
targets <- c("lab_up","lab_down","ho_up","ho_down")
print(colSums(peaks[c(targets,"lab_ns","tested_september")]))
saveRDS(peaks,file.path(young_tables,"adult_peak_sets.rds"))

# 2. Follow a selected adult gain through one P13 comparison.
# Total autosomal fragments and assignments in peaks with adult
# FDR above 0.5 provide two different denominators.
p13 <- group_positions(d,"P13")
example <- peak_measures(x,peaks$chrom,peaks$lab_up,peaks$lab_ns,d$frag_q15)
selected <- c(p13$ctrl,p13$mut)
print(data.frame(d[selected,c("track","genotype","frag_q15")],
     calls=example$target[selected],weak_evidence=example$comparator[selected],
     log_share=example$total["lib",selected],log_relative=example$total["rel",selected]))
print(welch_contrast(example$total["lib",],d,c(P13=1)))

# 3. Compare biological replicate variation with chromosome deletion
# variation. Only the former reflects variation across libraries.
# In the 1-versus-1 run, the replicate variance is unavailable.
summary <- relabels <- omitted <- measurements <- list()
for (label in targets) {
  measure <- peak_measures(x,peaks$chrom,peaks[[label]],peaks$lab_ns,d$frag_q15)
  n <- sum(peaks[[label]])
  measurements[[label]] <- measure
  for (scale in c("lib","rel")) {
    y <- measure$total[scale,]
    deletion <- measure[[scale]]
    effect <- numeric()
    by_chr <- list()
    for (run in runs) {
      id <- paste(label,scale,run)
      i <- group_positions(d,run)
      effect[run] <- difference(y,i)
      by_chr[[run]] <- difference_by_row(deletion,i)
      ci <- jackknife(effect[run],by_chr[[run]])
      replicate <- welch_contrast(y,d,setNames(1,run))
      stopifnot(isTRUE(all.equal(as.numeric(effect[run]),replicate$estimate)))
      row <- data.frame(site_set=label,n_sites=n,scale,run,n_ctrl=length(i$ctrl),n_mut=length(i$mut),
              effect=effect[run],ci,rep_lo=replicate$lo,rep_hi=replicate$hi,welch_df=replicate$df,row.names=NULL)
      if (min(lengths(i))>=2) {
        draws <- relabel(y,i)
        relabels[[id]] <- data.frame(site_set=label,scale,run,draws)
        row$relabel_n <- nrow(draws)
        row$relabel_p_two <- mean(draws$in_tail)
      }
      summary[[id]] <- row
      omitted[[id]] <- data.frame(site_set=label,scale,run,chromosome=autosomes,effect=by_chr[[run]])
    }

    # 4. A young/adult ratio is a ratio of two differences of log
    # shares. Delete the same chromosome from both before division.
    for (early in c("P13","P12")) for (older in c("a260404","a250724","a250917")) {
      name <- paste0("ratio_",early,"/",older)
      id <- paste(label,scale,name)
      value <- effect[early]/effect[older]
      ratios <- by_chr[[early]]/by_chr[[older]]
      summary[[id]] <- data.frame(site_set=label,n_sites=n,scale,run=name,effect=value,
                                    jackknife(value,ratios),row.names=NULL)
      omitted[[id]] <- data.frame(site_set=label,scale,run=name,chromosome=autosomes,effect=ratios)
    }
  }
}
report <- bind_rows(summary)
print(subset(report,site_set=="lab_up" & scale=="lib"))
write_precise(report,file.path(young_tables,"effects_aggregate.tsv"))
write_precise(bind_rows(relabels),file.path(young_tables,"effects_relabels.tsv.gz"))
write_precise(bind_rows(omitted),file.path(young_tables,"effects_omissions.tsv.gz"))
saveRDS(measurements,file.path(young_tables,"peak_shares.rds"))

# 5. Test the difference of genotype effects on the aggregate log
# share. The four-run comparison gives both runs of each age equal
# weight. Welch–Satterthwaite degrees of freedom use library variance.
weights <- list(a250917_minus_P13=c(a250917=1,P13=-1),
  adult2runs_minus_young2runs=c(a250917=.5,a250724=.5,P13=-.5,P12=-.5),
  P13_only=c(P13=1),a250917_only=c(a250917=1))
interactions <- list()
for (label in c("lab_up","lab_down")) for (name in names(weights)) {
  test <- welch_contrast(measurements[[label]]$total["lib",],d,weights[[name]])
  interactions[[paste(label,name)]] <- data.frame(site_set=label,scale="lib",contrast=name,test)
}
print(bind_rows(interactions))
write_precise(bind_rows(interactions),file.path(young_tables,"interaction_aggregate.tsv"))
cat("Saved all peak shares, deletions, reassignments and contrasts to",young_tables,"\n")
