# 29_dna_counts/section_29dn07_compare_choices.R
# Which part of the opposing CG response moves with the new data or with the denominator?
# Unit    one policy contrast within an identical assignment, genomic region and pool cohort
# Inputs  29dn05 center and 29dn06 flank results
# Outputs combined effect, sample and policy tables, interval decisions and paired release comparisons
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn07_compare_choices.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
centers <- fread(file.path(out,"center_effects.tsv.gz"))
flanks <- fread(file.path(out,"flank_effects.tsv.gz"))
effects <- rbind(centers,flanks)
pools <- rbind(fread(file.path(out,"center_samples.tsv.gz")),fread(file.path(out,"flank_samples.tsv.gz")))
key <- c("mode","group","region","min_cg","base","cohort")
stopifnot(!anyDuplicated(effects,by=key),
  !anyDuplicated(pools,by=c(setdiff(key,"cohort"),"sample")))
write_precise(effects,file.path(out,"quant_regions_effects.tsv.gz"))
write_precise(pools,file.path(out,"quant_regions_samples.tsv.gz"))

# 29dn07.1  Distinguish typed modification from all modified calls ----
# The typed sum is 5mCG plus 5hmCG, both as fractions of usable
# depth. The small unresolved component connects it to the fraction
# of all usable reads classified as modified. Depth itself uses reads per CpG.
summary <- dcast(effects,mode+group+region+min_cg+cohort~base,value.var="estimate")
stopifnot(max(abs(summary$sum-summary$mc-summary$hmc))<1e-8,
   summary[!is.na(full),max(abs(full-sum-unknown))]<1e-8)
write_precise(summary,file.path(out,"quant_regions_summary.tsv"))
outer <- summary[group=="complete" & region=="outer" & min_cg==10 & cohort=="adult"]
print(outer[,.(mode,mc,hmc,sum,full,unknown)])
print(summary[group %in% c("b1","b2") & mode=="equal" & region=="outer" &
      cohort %in% c("adult_B1","adult_B2"),.(group,cohort,mc,hmc,full)])

# 29dn07.2  Change support, release and aggregation one step at a time ----
# Hold the observed arms and cohort fixed. Each comparison joins
# one effect per measurement in both versions. The number of common
# rows depends on the measurements and minimum-CpG rules available.
pairs <- data.table(step=c("keep observed","new values","pool reads","mean coverage","minimum coverage","upper depth cap"),
   before=c("legacy","legacy_kept","equal","equal","equal","each5"),
   after=c("legacy_kept","equal","pooled","mean10","each5","each5_80"))
join <- setdiff(key,"mode")
fields <- c(join,"n","support","estimate","low","high","chr_low","chr_high")
changes <- list()
for (i in seq_len(nrow(pairs))) {
  old <- effects[mode==pairs$before[i],..fields]
  new <- effects[mode==pairs$after[i],..fields]
  paired <- merge(old,new,by=join,suffixes=c("_old","_new"))
  paired[,c("from","to"):=list(pairs$before[i],pairs$after[i])]
  paired[,difference:=estimate_new-estimate_old]
  paired[,changed_direction:=sign(estimate_new)!=sign(estimate_old)]
  paired[,changed_pool_interval:=(low_new>0)!=(low_old>0) | (high_new<0)!=(high_old<0)]
  paired[,changed_genomic_interval:=(chr_low_new>0)!=(chr_low_old>0) | (chr_high_new<0)!=(chr_high_old<0)]
  changes[[pairs$step[i]]] <- paired
}
comparison <- rbindlist(changes,idcol="step")
print(comparison[group=="complete" & region=="outer" & min_cg==10 & cohort=="adult" &
           base %in% c("mc","hmc"),.(step,base,estimate_old,estimate_new,difference)])
write_precise(comparison,file.path(out,"policy_changes.tsv.gz"))
cat("Saved",nrow(pools),"pool measurements and",nrow(effects),"effect rows in",out,"\n")
