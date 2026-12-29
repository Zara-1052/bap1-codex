# 72_tet_changes/section_72a_center_and_flank.R
# Is the 5hmCG response concentrated at sites open in adult Purkinje cells?
# Unit: an anchor with at least one measured dyad in each of two windows.
# Inputs: 71c anchors and 71e common, strict and PC-only DNA percentages.
# Outputs: 72_tet_changes/tables/{paired,paired_contrasts,spatial_eligibility}.tsv.gz,
# {element_groups,chromosome_draws}.rds and pc_late_sites.tsv.gz
# Working directory: research/R
# Rscript 72_tet_changes/section_72a_center_and_flank.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/region_groups.R")
source("shared/precision.R")
dir.create(tet_tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
elements <- pc_elements()
minimum_group <- 35L
zero_pp <- 1e-6
seed <- 966L
repetitions <- 2000L

# 1. A late site is detected in both adult replicates and neither
# P0 replicate. In the main comparison require common coverage in
# both the ±200 bp center and the two flanks 501–2,000 bp away.
groups <- element_groups(elements)
saveRDS(groups,file.path(tet_tables,"element_groups.rds"))
dna <- paired_regions("common",elements)
eligible <- dna$core$n>0 & dna$flank$n>0
late <- elements$source=="pc" & elements$pc0==0L & elements$pc56==2L
stopifnot(identical(late,groups$pc_late))
print(table(late,eligible))
trace <- data.frame(id=seq_len(nrow(elements))-1L,elements[c("chrom","center")],eligible,
          n_core=dna$core$n,n_flank=dna$flank$n,
          core_wt=dna$core$wt_h,core_tko=dna$core$tk_h,
          flank_wt=dna$flank$wt_h,flank_tko=dna$flank$tk_h) %>%
  mutate(core_delta=core_tko-core_wt,flank_delta=flank_tko-flank_wt,
         spatial=core_delta-flank_delta)
print(head(trace[late, ]))
print(summary(trace$spatial[late & eligible]))
write_precise(trace[late, ],file.path(tet_tables,"pc_late_sites.tsv.gz"))

# 2. Equal weight per anchor, including where two windows share
# dyads. Resample the nineteen chromosomes with replacement using
# the original generator. Use identical draws for every difference.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
draws <- array_from_file(rng$multinomial(19L,np$array(rep(1/19,19)),repetitions))
stopifnot(all(rowSums(draws)==19L))
colnames(draws) <- chromosomes
saveRDS(draws,file.path(tet_tables,"chromosome_draws.rds"))
take <- which(late & eligible)
point <- mean(trace$spatial[take])
repeat_means <- chromosome_means(trace[take,"spatial",drop=FALSE],elements$chrom[take],draws)
print(c(estimate=point,quantile(repeat_means,c(.025,.975))))

# 3. Define which groups are contrasted before summarizing the
# remaining assays. The comparator is always subtracted from group1.
pairs <- data.frame(
    group1=c("pc_late","pc_late_p7_0","pc_late_p7_0_distal","pc_late","gc_late","frank_late",
             "atac_loss","atac_loss_pc_late","gc_late_pc_late","frank_late_pc_late"),
    group0=c("pc_early","pc_late_p7_2","pc_both_p7_2_distal","pc_both","gc_early","frank_early",
             "atac_gain","atac_loss_pc_neither","gc_late_pc_neither","frank_late_pc_neither"))
stopifnot(all(c(pairs$group1,pairs$group0) %in% names(groups)))

# 4. Return one row per measured quantity and its two kinds of
# support. Counts of positive and negative differences use a small
# neutral zone around zero. Quantiles describe genomic variation.
summarize_panel <- function(panel,minimum) {
  x <- paired_regions(panel,elements)
  ok <- x$core$n>=minimum & x$flank$n>=minimum
  audit <- data.frame(support=panel,minimum,id=x$core$id,core=x$core$n,flank=x$flank$n,eligible=ok)
  center <- pc_changes(x$core)
  flank <- pc_changes(x$flank)
  signals <- list(core=center,flank=flank,coreMinusFlank=center-flank)
  estimates <- summary <- contrasts <- list()
  for (group in names(groups)) {
    idx <- which(groups[[group]] & ok)
    if (length(idx)<minimum_group) next
    for (window in names(signals)) {
      matrix <- as.matrix(signals[[window]][idx, ,drop=FALSE])
      observed <- colMeans(matrix)
      samples <- chromosome_means(matrix,elements$chrom[idx],draws)
      ci <- chromosome_limits(samples)
      key <- paste(group,window)
      estimates[[key]] <- list(mean=observed,samples=samples)
      summary[[key]] <- data.frame(support=panel,minimum,group,n_selected=sum(groups[[group]]),
          n=length(idx),core_sites=sum(x$core$n[idx]),flank_sites=sum(x$flank$n[idx]),
          window,key=names(observed),estimate=observed,lo=ci[,1],hi=ci[,2],
          pos=colSums(matrix>zero_pp),neg=colSums(matrix< -zero_pp),row.names=NULL)
    }
  }
  # First subtract within each bootstrap draw. Separate bounds
  # on each group would discard their shared spatial variation.
  for (j in seq_len(nrow(pairs))) for (window in names(signals)) {
    pair <- pairs[j, ]
    a <- estimates[[paste(pair$group1,window)]]
    b <- estimates[[paste(pair$group0,window)]]
    if (is.null(a) || is.null(b)) next
    ci <- chromosome_limits(a$samples-b$samples)
    contrasts[[paste(j,window)]] <- data.frame(support=panel,minimum,group1=pair$group1,
            group0=pair$group0,window,key=names(a$mean),estimate=a$mean-b$mean,
            lo=ci[,1],hi=ci[,2],row.names=NULL)
  }
  cat(panel,minimum,":",sum(ok),"eligible anchors\n")
  list(summary=bind_rows(summary),contrasts=bind_rows(contrasts),audit=audit)
}
# 5. Separate requirements for two strands, for PC-only observation
# and for more supporting dyads. The latter changes both windows.
runs <- list(summarize_panel("common",1L),summarize_panel("pconly",1L),
             summarize_panel("strict",1L),summarize_panel("common",3L))
measures <- bind_rows(lapply(runs,"[[","summary"))
contrasts <- bind_rows(lapply(runs,"[[","contrasts"))
audit <- bind_rows(lapply(runs,"[[","audit"))
print(filter(measures,group=="pc_late",key=="pcKO_h",window=="coreMinusFlank"))
print(filter(contrasts,group1=="pc_late",group0=="pc_early",window=="coreMinusFlank",key=="pcKO_h"))
write_precise(measures,file.path(tet_tables,"paired.tsv.gz"))
write_precise(contrasts,file.path(tet_tables,"paired_contrasts.tsv.gz"))
write_precise(audit,file.path(tet_tables,"spatial_eligibility.tsv.gz"))
cat("Saved regional effects and exclusions in",tet_tables,"\n")
