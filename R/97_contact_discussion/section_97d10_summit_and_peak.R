# 97_contact_discussion/section_97d10_summit_and_peak.R
# Does the 2E H2AK119ub depletion survive using full intervals?
# Slide 21 and HTML 37. Unit is a tested peak or a six-test mark family.
# Inputs from 31a, b and d and 30d are the peak workbooks, masks, label
# tests and the lab loop calls used in the December 20 comparison.
# Outputs under 97_contact_discussion/tables are peak_widths.tsv,
# loop_overlap.tsv, overlap_family.tsv and overlap_changes.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d10_summit_and_peak.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
input <- "31_panels/tables"
tables <- "97_contact_discussion/tables"
assays <- readRDS(file.path(input,"paper_peaks.rds"))$adult
mask <- readRDS(file.path(input,"panel_regions.rds"))$mask
loops <- fread("30_loops/tables/lab_loops.tsv.gz")[age=="adult" & mask=="lab"]
geometries <- c(annotation="summit",full="full",live="archive_full")
draws <- 1000000L
seed <- 42L
cutoff <- .05

# 1. Widths refer to all tested workbook rows, before exclusion. Multiple
# rows can share one annotation interval. Retain the workbook row identity.
ub <- assays$K119ub
widths <- ub[,.(source_row,chrom=Peak_Chr,start,end,Peak_Start,Peak_End,
               summit_bp=end-start+1,full_bp=Peak_End-Peak_Start+1)]
print(widths[summit_bp!=401])
print(widths[,.(tested=.N,at_401=sum(summit_bp==401),median_full=median(full_bp))])
write_precise(widths,file.path(tables,"peak_widths.tsv"))

# 2. Collapse adjacent anchors before masking the targets. Apply the same
# mask separately to each peak definition. For one comparison show every
# term entering the odds ratio and the chromosome omission interval.
arms <- unique_arms(loops,mask,mask_before_merge=FALSE)
targets <- lapply(arm_targets(arms),unmasked,mask=mask)
one_cell <- function(shape) {
  tested <- unmasked(peak_regions(ub,shape),mask)
  tested[,overlap:=hits(tested,targets$loops_up)]
  counts <- function(x) {
    loss <- sum(x$down)
    hits <- sum(x$down & x$overlap)
    other <- sum(!x$down)
    other_hits <- sum(!x$down & x$overlap)
    data.table(n=loss,hits,other_n=other,other_hits,
               log2OR=log_odds(hits,loss,other_hits,other))
  }
  estimate <- counts(tested)
  omitted <- vapply(autosomes,function(ch) counts(tested[chrom!=ch])$log2OR,0)
  half <- qt(.975,18)*sqrt(18*mean((omitted-mean(omitted))^2))
  estimate[,chr_lo:=log2OR-half]
  estimate[,chr_hi:=log2OR+half]
  estimate
}
loss <- rbindlist(lapply(geometries,one_cell),idcol="geometry")
print(loss)

# 3. The label shuffle samples from the tested set of the same mark.
# Reset seed 42 at each six-cell family. For each cell, count overlap
# with rhyper over one million draws. BH uses two directions times three
# anchor classes. A label test and a genomic interval answer different
# questions about the same observed odds.
family <- function(x,name,shape) {
  tested <- unmasked(peak_regions(x,shape),mask)
  choices <- setNames(list(tested[up==TRUE],tested[down==TRUE]),paste0(name,c("_up","_down")))
  values <- test_label_family(choices,targets,tested,seed,draws)
  values[,.(mark=name,query=QuerySet,target=TargetSet,n=n_query,hits=observed,
            N=n_universe,all_hits=n_target_in_universe,OR_log=log2OR,
            p_perm,exact_p,adj=padj,exact_adj)]
}
rows <- list()
for (version in names(geometries)) {
  cases <- lapply(names(assays),function(name) family(assays[[name]],name,geometries[[version]]))
  rows[[version]] <- rbindlist(cases)
  cat(version,nrow(rows[[version]]),"tests\n")
}
family_results <- rbindlist(rows,idcol="geometry")
q <- family_results[query=="K119ub_down" & target=="loops_up",.(geometry,adj,exact_adj)]
loss <- merge(loss,q,by="geometry")
loss[,passes:=adj<cutoff]
print(loss)
write_precise(loss,file.path(tables,"loop_overlap.tsv"))
write_precise(family_results,file.path(tables,"overlap_family.tsv"))

# 4. Count sign reversals separately from significance changes. In
# particular the gain query is a different row from the loss query.
effects <- dcast(family_results,mark+query+target~geometry,value.var=c("OR_log","adj"))
effects[,sign_changed:=sign(OR_log_annotation)!=sign(OR_log_full)]
effects[,call_changed:=(adj_annotation<cutoff)!=(adj_full<cutoff)]
effects[,later_call_changed:=(adj_full<cutoff)!=(adj_live<cutoff)]
print(effects[sign_changed | call_changed | later_call_changed])
write_precise(effects,file.path(tables,"overlap_changes.tsv"))
cat("Saved peak widths, chromosome intervals and all label tests in",tables,"\n")
