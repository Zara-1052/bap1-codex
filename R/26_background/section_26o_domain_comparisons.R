# 26_background/section_26o_domain_comparisons.R
# Which difference in matching rules explains a shift in the contrast?
# Unit: one mark, age, side and collection date or RING1B pair.
# Inputs: 26l independent strata and the earlier 22f matched cells
# for both the positive-TLEN subset and the later two-sided conversion.
# Outputs: tables/compartment/comparisons with each specification,
# a wide difference table, quiet contrasts and the two conversion checks.
# Working directory: research/R
# Rscript 26_background/section_26o_domain_comparisons.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_background/domain_contrasts.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"comparisons")
dir.create(out,showWarnings=FALSE)
study <- readRDS(file.path(root,"strata.rds"))
original <- "22_ubiquitin/tables"
old_directories <- c(half=file.path(original,"historical/compartment"),
                     read1=file.path(original,"compartment"))
names_table <- unique(study$libraries[assay!="me3_adult",
    .(assay,unit=contrast,mark,age=stage,reported=original_unit)])
stopifnot(!anyDuplicated(names_table,by=c("assay","unit")))
write_precise(names_table,file.path(out,"collection_keys.tsv"))

# 26o.1  Recover the earlier estimates from the original choice of cells ----
# Use the R counts from 22, before the independent choice of readable
# territory and H3K27ac boundary. Keep the original unit labels.
previous_contrasts <- function(path) {
  old <- fread(file.path(path,"paired_cells.tsv.gz"))[focal=="me3_only"]
  eligible <- unique(names_table[,.(mark,age,unit=reported)])
  original <- merge(old,eligible,by=c("mark","age","unit"))
  original[,q:=pcq+1L]
  parts <- side_sets(original)
  rbindlist(lapply(names(parts),function(k) {
    side_name <- if (k=="pooled") "all" else k
    parts[[k]][,.(value=weighted.mean(difference,w),n_strata=.N,
                  domain_bins=sum(w),side=side_name),by=.(mark,age,unit)]
  }))
}
old <- rbindlist(lapply(old_directories,previous_contrasts),idcol="conversion")
write_precise(old[conversion=="half",!"conversion"],file.path(out,"opus_per_unit_from_opus_counts.tsv"))
write_precise(old,file.path(out,"earlier_contrasts.tsv"))

# 26o.2  Change one decision at a time on the independent counts ----
# The first version inserted half a molecule in observed cells only.
# Compare explicit zero filling, omitting the pseudocount with a minimum
# of ten, splitting the middle distance group, and changing the PC1 cut.
rules <- data.table(
  spec=c("replica_opus","replica_but_zero_filled","replica_but_no_pseudo_thin10",
         "replica_but_dist_split_20_50_100","replica_but_quintiles_bins50","blind_primary"),
  pc=c("qu","qu","qu","qu","bins50","bins50"),
  distance=c("original","original","original","split20","original","split20"),
  pseudo=c(.5,.5,0,.5,.5,0),omit_zero=c(TRUE,FALSE,FALSE,TRUE,TRUE,FALSE),
  minimum=c(0L,0L,10L,0L,0L,10L))
write_precise(rules,file.path(out,"specifications.tsv"))
alternatives <- paired <- zero_fill <- list()
for (i in seq_len(nrow(rules))) {
  decision <- rules[i]
  strata <- match_cells(study,decision$pc,decision$distance)
  for (conversion in c("half","full","read1")) {
    units <- historical_units(study$libraries,requested=conversion,all_marks=FALSE)
    change <- within_strata(strata,units,pseudo=decision$pseudo,minimum=decision$minimum,
                            omit_zeros=decision$omit_zero,denominator="with_pc")
    # The archived zero-fill comparison populated cells seen at least
    # once anywhere in that assay. Preserve the additional consequence
    # of filling every territory cell, including never-observed cells.
    if (decision$spec=="replica_but_zero_filled") {
      present <- merge(strata,units,by="id")[,.(observed=any(D>0L) & any(Q>0L)),by=.(assay,group)]
      every <- estimate_grid(change,FALSE)[weights=="territory"]
      change <- merge(change,present,by=c("assay","group"))
      change[observed==FALSE,keep:=FALSE]
      limited <- estimate_grid(change,FALSE)[weights=="territory"]
      zero_fill[[conversion]] <- merge(every[,.(assay,unit,side,all_cells=value)],
           limited[,.(assay,unit,side,reported=value)],by=c("assay","unit","side"))
      change[,observed:=NULL]
    }
    id <- paste(conversion,i)
    paired[[id]] <- cbind(spec=decision$spec,conversion=conversion,change)
    result <- estimate_grid(change,FALSE)[weights=="territory"]
    result[side=="pooled",side:="all"]
    same_date <- merge(result,names_table,by=c("assay","unit"))
    stopifnot(nrow(same_date)==nrow(result))
    alternatives[[id]] <- cbind(conversion=conversion,spec=decision$spec,
           same_date[,.(mark,age,unit=reported,side,value,n_strata,domain_bins=domain_bins_used)])
  }
}
alternatives <- rbindlist(alternatives)
strata <- rbindlist(paired,use.names=TRUE)
alternative_fill <- rbindlist(zero_fill,idcol="conversion")
alternative_fill[,effect_of_including_absent_cells:=all_cells-reported]
write_precise(alternative_fill,file.path(out,"unobserved_cells.tsv"))
write_precise(strata,file.path(out,"specification_cells.tsv.gz"))
rows <- rbind(alternatives,old[,spec:="opus_reported"],use.names=TRUE)
historical <- rows[conversion=="half",!"conversion"]
wide <- dcast(historical,mark+age+side+unit~spec,value.var="value")
for (s in rules$spec) wide[,(paste0("diff_",s)):=get(s)-opus_reported]
print(wide[mark=="ring1b",.(side,unit,opus_reported,replica_opus,blind_primary,diff_blind_primary)])
write_precise(historical,file.path(out,"b_spec_comparison_per_unit.tsv"))
write_precise(wide,file.path(out,"b_spec_comparison_wide.tsv"))
write_precise(rows,file.path(out,"specifications_by_conversion.tsv"))
deltas <- melt(wide,id.vars=c("mark","age","side","unit"),measure.vars=paste0("diff_",rules$spec),
               variable.name="difference",variable.factor=FALSE)
summary <- deltas[,.(max_abs=max(abs(value)),more_than_003=sum(abs(value)>.03),n=.N),by=difference]
print(summary)
write_precise(summary,file.path(out,"difference_summary.tsv"))

# 26o.3  Restore both signs with pair-minimum quality ----
# This comparison used the unsplit 20–100 kb distance class. Restrict
# explicitly to distances beyond 5 kb on the two affected assays.
versions <- rbindlist(lapply(c("half","full"),function(version) {
  x <- strata[spec=="replica_opus" & conversion==version & assay %in% c("me3_p12","ring1b_adult") &
              !dist %in% c("in_peak","0-5kb")]
  delta <- estimate_grid(x,FALSE)[weights=="territory"]
  delta[side=="pooled",side:="all"]
  delta[assay=="ring1b_adult",assay:="ring1b"]
  delta[,.(assay,unit,side,value,conversion=version)]
}))
half_full <- dcast(versions,assay+side+unit~conversion,value.var="value")
half_full[,full_minus_half:=full-half]
print(half_full[order(-abs(full_minus_half))][1:4])
write_precise(half_full,file.path(out,"full_vs_half_matched_opus_spec.tsv"))

# 26o.4  What happens to the quiet comparison itself? ----
# Include all quiet distances for the quintile estimates, but only bins
# beyond 5 kb when separating the lower, middle and upper groups by
# distance. Use readable fragments with a PC1 value as denominator.
labels <- study$territory
meta <- study$libraries[assay=="ub_adult"]
molecules <- study$counts[,meta$id,drop=FALSE]
valid <- labels$cls>0L & !is.na(labels$qu)
total <- colSums(molecules[valid,,drop=FALSE])
quiet <- valid & labels$cls %in% 6:7
bins <- labels[quiet,.(q=qu-1L,db,dist=distance_groups$original[db+1L])]
bins[,side:=fcase(q>=3L,"A",q<=1L,"B",default="mid")]
bins[,ds_ab:=paste0("('",dist,"', '",side,"')")]
bins[db<2L,ds_ab:=NA_character_]
summary_rows <- list()
for (j in seq_len(nrow(meta))) {
  bins[,n:=molecules[quiet,j]]
  quintiles <- bins[,.(n=sum(n)),by=q][,.(kind="q",stratum=sprintf("%.1f",q),n)]
  by_distance <- bins[!is.na(ds_ab),.(n=sum(n)),by=ds_ab][,.(kind="ds_ab",stratum=ds_ab,n)]
  summary_rows[[j]] <- cbind(meta[j,.(lib,unit,genotype)],rbind(quintiles,by_distance),total=total[j])
}
quiet_cells <- rbindlist(summary_rows)
quiet_cells[,l2:=log2(n/total)]
effects <- quiet_cells[,.(eff=mean(l2[genotype=="mut"])-mean(l2[genotype=="ctrl"])),
                       by=.(kind,stratum,unit)]
means <- effects[,.(mean=mean(eff),n_neg=sum(eff<0),n=.N),by=.(kind,stratum)]
print(means[kind=="q"][order(stratum)])
write_precise(quiet_cells,file.path(out,"quiet_library_counts.tsv"))
write_precise(effects,file.path(out,"o3_quiet_strata_ub_adult_by_date.tsv"))
write_precise(means,file.path(out,"quiet_strata_means.tsv"))
cat("Saved matched rule comparisons in",out,"\n")
