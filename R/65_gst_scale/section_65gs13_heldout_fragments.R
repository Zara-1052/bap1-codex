# 65_gst_scale/section_65gs13_heldout_fragments.R
# Do September-selected GST gains recur outside the selecting libraries?
# Unit    A within-library log2 enrichment, or its mutant–control mean difference.
# Inputs  65gs08 September tests, 65ga08 q30 unique pairs and 65gs12 union counts.
# Outputs 65_gst_scale/tables/ heldout_libraries.tsv, heldout_contrasts.tsv,
#         heldout_changes.tsv, scale_spread.tsv, frip_age.tsv, sec75_closure.tsv,
#         ns_aggregate_vs_median.tsv and nonsignificant_peaks.rds.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs13_heldout_fragments.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
x <- gst_counts("feb","q30u")
peaks <- gst_region("feb")
selected <- read_scale("models/b250917__diffbind_full__cond.rds")$table
distinct <- read_scale("unique_peak_counts.tsv")
sizes <- read_scale("size_factors.tsv")
stopifnot(identical(peaks$peak_id,selected$peak_id),identical(colnames(x),lib$track),
   identical(lib$track,distinct$track),identical(lib$track,sizes$track))

# 1. Only September adults entered selection. A ratio of counts
# from one library cancels any common multiplicative depth factor.
# Preserve the original sum, correct the outside denominator first,
# then require distinct fragments in numerator and denominator.
up <- selected$padj<threshold & selected$log2FC>0
down <- selected$padj<threshold & selected$log2FC<0
cat(sum(up),"selected gains and",sum(down),"selected losses\n")
measure <- function(name,gain,loss,total,outside) {
  data.frame(assignment=name,lib[c("track","stage","batch","genotype")],
        E_up=log2(gain/total),E_down=log2(loss/total),E_upbg=log2(gain/outside),
        FRiP=log2(total/lib$frag_q30u),gain,loss,total,outside,row.names=NULL)
}
gain <- colSums(x[up,])
loss <- colSums(x[down,])
all <- colSums(x)
measured <- bind_rows(
  measure("original",gain,loss,all,lib$frag_q30u-all),
  measure("outside_only",gain,loss,all,lib$frag_q30u-distinct$all),
  measure("unique",distinct$september_up,distinct$september_down,distinct$all,lib$frag_q30u-distinct$all))
print(head(measured))
write_precise(measured,file.path(scale_tables,"heldout_libraries.tsv"))

# 2. Estimate mutant minus control from the library log2 ratios.
# Keep the measured ranges, including the single April pair.
groups <- split(measured,interaction(measured$assignment,measured$stage,measured$batch,drop=TRUE))
range_text <- function(x) sprintf("%.3f..%.3f",min(x),max(x))
contrast <- function(d) {
  ctrl <- d$genotype=="ctrl"
  mut <- d$genotype=="mut"
  row <- data.frame(assignment=d$assignment[1],stage=d$stage[1],batch=d$batch[1],n_ctrl=sum(ctrl),n_mut=sum(mut),
                    in_sample=d$stage[1]=="adult" & d$batch[1]==250917)
  for (field in c("E_up","E_down","E_upbg","FRiP")) {
    v <- d[[field]]
    row[[paste0(field,"_mut_minus_ctrl")]] <- mean(v[mut])-mean(v[ctrl])
    row[[paste0(field,"_ctrl_range")]] <- range_text(v[ctrl])
    row[[paste0(field,"_mut_range")]] <- range_text(v[mut])
  }
  row
}
estimates <- bind_rows(lapply(groups,contrast))
print(estimates %>% dplyr::select(assignment,stage,batch,ends_with("mut_minus_ctrl")))
fields <- grep("mut_minus_ctrl$",names(estimates),value=TRUE)
changes <- estimates[estimates$assignment!="original",c("assignment","stage","batch",fields)]
base <- estimates[estimates$assignment=="original",]
idx <- match(paste(changes$stage,changes$batch),paste(base$stage,base$batch))
for (field in fields) changes[[field]] <- changes[[field]]-base[[field]][idx]
write_precise(estimates,file.path(scale_tables,"heldout_contrasts.tsv"))
write_precise(changes,file.path(scale_tables,"heldout_changes.tsv"))

# 3. Group log2 peak fractions by age before converting back to a
# geometric mean fraction. Compare the spread of library offsets
# with the genotype contrast, omitting groups with no replication.
age <- measured %>% mutate(age=ifelse(stage=="adult","adult","young")) %>%
   group_by(assignment,age,genotype) %>% summarise(mean=mean(FRiP),count=n(),
     min=min(FRiP),max=max(FRiP),frip_share=2^mean,.groups="drop")
print(age)
write_precise(age,file.path(scale_tables,"frip_age.tsv"))
spread <- sizes %>% tidyr::pivot_longer(c(sf_aut_q15,sf_share_q30u,sf_background,sf_percentile,sf_outside),
      names_to="scale",values_to="exposure") %>%
  mutate(value=log2(exposure/sf_diffbind_full)) %>% group_by(scale,stage,batch,genotype) %>%
  summarise(n=n(),sd=sd(value),range=max(value)-min(value),.groups="drop") %>% filter(n>1)
write_precise(spread,file.path(scale_tables,"scale_spread.tsv"))

# 4. If the share at gains increases, the share left for everything
# else decreases mechanically. Use arithmetic group means of the
# original shares, then the corrected single-template definition.
lab_up <- peaks$FDR<threshold & peaks$Fold>0
closure <- function(label,up_count,all_count) {
  lib %>% mutate(gain=up_count/frag_q30u,total=all_count/frag_q30u) %>% group_by(stage,batch) %>%
    summarise(assignment=label,share_in_lab_UP_ctrl=mean(gain[genotype=="ctrl"]),
       share_in_lab_UP_mut=mean(gain[genotype=="mut"]),log2_UP_share_mut_over_ctrl=log2(share_in_lab_UP_mut/share_in_lab_UP_ctrl),
       predicted_dilution_rest=log2((1-share_in_lab_UP_mut)/(1-share_in_lab_UP_ctrl)),
       share_in_all_windows_ctrl=mean(total[genotype=="ctrl"]),share_in_all_windows_mut=mean(total[genotype=="mut"]),
       predicted_dilution_outside_windows=log2((1-share_in_all_windows_mut)/(1-share_in_all_windows_ctrl)),.groups="drop")
}
constraints <- bind_rows(closure("original",colSums(x[lab_up,]),all),closure("unique",distinct$lab_up,distinct$all))
print(constraints)
write_precise(constraints,file.path(scale_tables,"sec75_closure.tsv"))

# 5. A ratio of sums over all nonsignificant windows is influenced
# by strong windows. Compare it with the median of individual ratios,
# which excludes windows with zero in either genotype. Assign count
# fifths by first rank to preserve ties in February release order.
ns <- peaks$FDR>=threshold
share <- sweep(x[ns,],2,lib$frag_q30u,"/")
aggregates <- site_ratios <- list()
for (batch in c("250724","250917","260404")) {
  use <- lib$stage=="adult" & lib$batch==batch
  control <- rowMeans(share[,use & lib$genotype=="ctrl",drop=FALSE])
  mutant <- rowMeans(share[,use & lib$genotype=="mut",drop=FALSE])
  ok <- control>0 & mutant>0
  win <- log2(mutant[ok]/control[ok])
  counts <- rowSums(x[ns,use,drop=FALSE])
  rank <- rank(counts[ok],ties.method="first")
  fifth <- cut(rank,quantile(rank,seq(0,1,.2)),labels=FALSE,include.lowest=TRUE)
  summary <- data.frame(batch,n_windows=sum(ok),aggregate_log2=log2(sum(mutant)/sum(control)),
             median_window_log2=median(win),all_ns=sum(ns),aggregate_same_windows=log2(sum(mutant[ok])/sum(control[ok])))
  for (k in 1:5) {
    j <- which(ok)[fifth==k]
    summary[[paste0("aggregate_q",k,"_by_count")]] <- log2(sum(mutant[j])/sum(control[j]))
  }
  aggregates[[batch]] <- summary
  bin <- rep(NA_integer_,length(ok))
  bin[ok] <- fifth
  site_ratios[[batch]] <- data.frame(peak_id=peaks$peak_id[ns],control,mutant,ok,counts,bin)
}
print(bind_rows(aggregates))
saveRDS(site_ratios,file.path(scale_tables,"nonsignificant_peaks.rds"))
write_precise(bind_rows(aggregates),file.path(scale_tables,"ns_aggregate_vs_median.tsv"))
cat("Saved scale-independent genotype comparisons and denominator tests in",scale_tables,"\n")
