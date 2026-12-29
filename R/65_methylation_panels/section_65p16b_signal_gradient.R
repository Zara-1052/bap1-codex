# 65_methylation_panels/section_65p16b_signal_gradient.R
# Does the GST loss rate rise with control H3K27me3 without calling reference peaks?
# Unit    One tested GST peak, ranked by its mean signal or the mean over ±2 kb.
# Inputs  65p05 labels, 65p12 concentration deciles, 65p16 control measurements.
# Outputs 65_methylation_panels/tables/ control_deciles.tsv, control_top.tsv,
#         signal_order.tsv, signal_groups.rds and top_strata.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p16b_signal_gradient.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/autosome_resampling.R")
source("65_methylation_panels/polycomb_odds.R")
g <- read_panel_file("gst_states.rds")
tracks <- read_panel_file("control_measures.rds")
conc <- read_panel_file("peak_odds_inputs.rds")$conc$id
dn <- g$mecp2_class=="MeCP2 Down"
up <- g$mecp2_class=="MeCP2 Up"
other <- g$mecp2_class=="Not Significant"
stopifnot(identical(tracks$k27me3$input_row,g$input_row),all(is.finite(tracks$k27me3$mean)))

# 1. The original analysis broke equal-signal ties by file order.
# This can split zero signal across bins. Repeat in genomic order
# and keep tied signals together as a separate sensitivity analysis.
core <- tracks$k27me3$mean
wide <- tracks$k27me3$mean_2kb
genomic <- order(g$chr,g$start,g$end,method="radix")
cat("Control signal zeros",sum(core==0),"of",length(core),
    "peaks, nondecreasing FDR in file order",!is.unsorted(g$FDR),"\n")
rank_groups <- function(x) {
  primary <- quantile_group(x,10,equal_count=TRUE)$id
  reordered <- integer(length(x))
  reordered[genomic] <- quantile_group(x[genomic],10,equal_count=TRUE)$id
  grouped <- quantile_group(x,10,equal_count=FALSE)$id
  list(input=primary,genomic=reordered,unsplit=grouped)
}
windows <- list("peak interval"=core,"peak +-2kb"=wide)
assignments <- lapply(windows,rank_groups)
print(table(input=assignments[[1]]$input,genomic=assignments[[1]]$genomic))
saveRDS(assignments,file.path(panel_dir,"signal_groups.rds"))

# 2. Rates use all peaks per decile. Distinguish them from the
# fraction of all losses captured by that decile.
summaries <- top <- terms <- list()
for (window in names(windows)) {
  x <- windows[[window]]
  for (version in names(assignments[[window]])) {
    id <- paste(window,version)
    bin <- assignments[[window]][[version]]
    summaries[[id]] <- bind_rows(lapply(sort(unique(bin)),function(k) {
      i <- bin==k
      data.frame(window,version,decile=k,ctrl_H3K27me3_decile=paste0("D",k),n=sum(i),
         k27me3_range=sprintf("%.3g-%.3g",min(x[i]),max(x[i])),n_down=sum(dn[i]),n_up=sum(up[i]),
         pct_down=100*mean(dn[i]),pct_up=100*mean(up[i]),
         pct_overlapping_H3K27me3_peak=100*mean(g$H3K27me3[i]),
         pct_overlap_bed=100*mean(g$me3_bed[i]),mean_log2_fold=mean(g$Fold[i]),median_Conc=median(g$Conc[i]),
         share_of_down_pct=100*sum(dn[i])/sum(dn),zero=sum(x[i]==0),median_fdr=median(g$FDR[i]))
    }))

    # 3. Compare the highest group with all others. Here the source
    # adds 0.5 to every cell of every concentration stratum, even when
    # all cells are nonzero. Also report the unsmoothed estimate.
    cells <- odds_cells(dn,other,bin==max(bin))
    totals <- colSums(cells)
    adjusted <- mh_estimate(cells,conc,"all")
    direct <- mh_estimate(cells,conc,"none")
    terms[[id]] <- transform(adjusted$terms,window=window,version=version)
    top[[id]] <- data.frame(window,version,down_top=totals[1],down_rest=totals[2],
        below_top=totals[3],below_rest=totals[4],pct_down_in_top_decile=100*totals[1]/sum(dn),
        pct_below_in_top_decile=100*totals[3]/sum(other),OR_fisher=sample_or(totals),p=two_sided(totals),
        OR_MH_conc_deciles=adjusted$ratio,OR_unsmoothed=direct$ratio,
        spearman_k27me3_vs_fold_all_peaks=cor(x,g$Fold,method="spearman"))
  }
}
rates <- bind_rows(summaries)
comparisons <- bind_rows(top)
historical <- filter(rates,version=="input",window=="peak interval")
print(historical)
print(comparisons)
stopifnot(all(historical$n==historical$n[1]))
write_precise(historical,file.path(panel_dir,"control_deciles.tsv"))
write_precise(comparisons,file.path(panel_dir,"control_top.tsv"))
write_precise(rates,file.path(panel_dir,"signal_order.tsv"))
write_precise(bind_rows(terms),file.path(panel_dir,"top_strata.tsv"))
cat("Saved both window sizes under three tie rules in",panel_dir,"\n")
