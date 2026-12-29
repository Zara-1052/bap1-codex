# 29_contacts/section_29z14_regional_effects.R
# How different are the measured chromatin responses across Zic intervals?
# Unit    one named region or one of 16 qualifying summits, in one developmental cohort
# Inputs  29z12 and 29z13 library panels, 01 and 02 recorded sample assignments
# Outputs 29_contacts/tables/ zic_effects.tsv.gz and zic_summit_effects.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z14_regional_effects.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_estimates.R")
named_regions <- readRDS(file.path(zic_root,"zic_tracks.rds"))[region!="tile"]
summits <- readRDS(file.path(zic_root,"zic_summit_libraries.rds"))
stopifnot(!anyDuplicated(named_regions$region),!anyDuplicated(summits$region))

# 29z14.1  Follow H3K27me3 at one summit ----
# A larger H2AK119ub gain need not imply a larger response in
# H3K27me3. Compare the two marks on the same centered DNA windows.
libraries <- primary[stage=="adult" & mark=="me3"][order(condition,batch,replicate)]
raw <- as.numeric(unlist(summits[region=="ub_295",libraries$track,with=FALSE]))
print(libraries[,.(track,condition,batch,signal=raw,log_signal=log2(1+raw))])
me3 <- mark_effect(summits,"adult","me3",single=TRUE)
print(me3[region %in% c("ub_295","ub_223","ub_1912","ub_2858")])
print(pools[,.(n=.N),by=.(stage,block,condition)])

# 29z14.2  Keep single-locus intervals separate from paired site tests ----
# Use each biological library or DNA pool once and preserve known
# strata. Pointwise intervals describe these selected regions. 29z15
# tests an actual within-library difference between two regions.
region_effects <- assay_effects(named_regions)
summit_effects <- assay_effects(summits,single=TRUE)
print(region_effects[region %in% c("P7_90698","P7_91957") & stage=="adult",
                     .(region,mark,units,n_per_group,control,mutant,effect,low,high)])
print(summit_effects[region %in% c("ub_295","ub_223") & stage=="adult",
                     .(region,mark,units,n_per_group,control,mutant,effect,low,high)])
write_precise(region_effects,file.path(zic_root,"zic_effects.tsv.gz"))
write_precise(summit_effects,file.path(zic_root,"zic_summit_effects.tsv"))
cat(sprintf("Saved %d named-interval and %d summit effects in %s\n",
            nrow(region_effects),nrow(summit_effects),zic_root))
