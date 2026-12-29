# 28_spike/section_28o2_excluded_fragments.R
# Do the written guard widths completely describe the excluded bases?
# Unit: one expanded mask interval, then a gap between those intervals.
# Inputs: 28o union of padded annotation features.
# Outputs: tables/reference/ bridged mask, affected gaps and sensitivity
# limits. Use the simple union separately as a comparison.
# Working directory: research/R
# Rscript 28_spike/section_28o2_excluded_fragments.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "28_spike/tables/reference"
union <- fread(file.path(out,"ecoli_mask.tsv"))
# The earlier methods list 46 merged intervals. Straight union of
# the specified padded genes gives 50. A cut at 3 kb recovers all
# retained coordinates. The exact command for this step is missing.
# Preserve every other gap limit giving the same geometry.
bridge <- 3000L
setorder(union,chrom,start,end)
union[,gap:=start-shift(end),by=chrom]
union[,group:=cumsum(is.na(gap) | gap>bridge)]
historical <- union[,.(chrom=chrom[1L],start=min(start),end=max(end),
                        kind=paste(unique(kind),collapse=",")),by=group][,!"group"]
gaps <- union[!is.na(gap),.(chrom,left=start-gap,right=start,gap,bridged=gap<=bridge)]
limits <- gaps[,.(minimum=max(gap[bridged]),maximum=min(gap[!bridged])-1L)]
print(gaps[bridged==TRUE])
print(limits)
cat(nrow(union),"intervals with",sum(union$end-union$start),"bases before bridging\n")
cat(nrow(historical),"intervals with",sum(historical$end-historical$start),"bases after bridging\n")
write_precise(historical,file.path(out,"bridged_mask.tsv"))
write_precise(gaps,file.path(out,"gaps.tsv"))
write_precise(limits,file.path(out,"equivalent_bridges.tsv"))
cat("Saved both exclusion definitions in",out,"\n")
