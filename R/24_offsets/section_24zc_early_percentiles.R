# 24_offsets/section_24zc_early_percentiles.R
# What would the 99th-percentile rule do if the mark labels changed
# before normalization? This is separate from relabeling plotted tracks.
# Unit is a native 50 bp input height and its multiplicity in one library.
# Inputs are 24zb counts, 24za assignments and the 24q manual mask.
# Outputs are tables/identity/support.tsv, repeat_tracks.tsv and repeat_offsets.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24zc_early_percentiles.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("24_offsets/height_distributions.R")
source("24_offsets/set_offsets.R")
out <- "24_offsets/tables/identity"
assignment <- fread(file.path(out,"assignments.tsv"),na.strings="NA")
chromosomes <- c(mouse_autosomes,"chrX")
versions <- c("recorded","exchange","exclude")
marks <- c("zac","zub")
references <- c(zac="early_zac_ctrl_all_1",zub="early_zub_ctrl_all_1")
blocks <- lapply(file.path(out,"bins",paste0(chromosomes,".rds")),readRDS)
support <- rbindlist(lapply(blocks,"[[","support"))
heights <- rbindlist(lapply(blocks,"[[","heights"))
write_precise(support,file.path(out,"support.tsv"))
print(support[,.(input=sum(base_bins),plotted=sum(plotted_bins),added=sum(added),
                 removed=sum(removed),different=sum(different)),by=.(version,mark)])

# 24zc.1  Count exactly how many zeros belong in a track's distribution ----
# The nonzero heights of a given track do not change when the other
# libraries change. A newly admitted bin in that track contributes zero.
on_union <- function(z,key,n) {
  tab <- z[z[[key]]>0 & unmasked>0,.(height=get(key),bins=unmasked)]
  n_zero <- n-sum(tab$bins)
  stopifnot(n_zero>=0L)
  if (n_zero>0L) tab <- rbind(tab,data.table(height=0,bins=n_zero))
  quantiles(tab,.99)
}
first <- heights[track==references[["zac"]]]
amount <- support[version=="recorded" & mark=="zac",sum(base_bins)]
cat(references[["zac"]],"input p99",on_union(first,"input",amount),"\n")

# 24zc.2  Re-estimate input percentiles within each proposed mark ----
# Follow the lab script. Its first sample supplies the target percentile.
# Use control 1 for each mark in all three scenarios. Check the assumption
# by reproducing the recorded plots at every observed height.
repeats <- transforms <- list()
for (mode in versions) {
  for (assay in marks) {
    group <- assignment[assignment[[mode]] %in% assay]
    records <- support[version==mode & mark==assay]
    n <- sum(records$base_bins)
    n_display <- sum(records$plotted_bins)
    group[,input_p99:=vapply(track,function(id)on_union(heights[track==id],"input",n),numeric(1L))]
    group[,fixed_p99:=vapply(track,function(id)on_union(heights[track==id],"plotted",n_display),numeric(1L))]
    target <- group[track==references[[assay]],input_p99]
    stopifnot(length(target)==1L,target>0)
    group[,factor:=input_p99/target]
    for (i in seq_len(nrow(group))) {
      id <- group$track[i]
      h <- heights[track==id]
      # Round each height to two decimal places before storing the
      # BigWig score as float32, just as in the original processing.
      h[,repeated:=float32(round(input/group$factor[i],2L))]
      transforms[[paste(mode,id)]] <- unique(h[,.(version=mode,mark=assay,track=id,input,plotted,repeated)])
      repeated_p99 <- on_union(h,"repeated",n)
      different <- h$repeated!=h$plotted
      a <- h[autosome==TRUE]
      repeats[[paste(mode,id)]] <- data.table(version=mode,mark=assay,track=id,
          condition=group$condition[i],recorded=group$recorded[i],n_bins=n,plotted_bins=n_display,
          input_p99=group$input_p99[i],fixed_p99=group$fixed_p99[i],reference=references[[assay]],
          target=target,factor=group$factor[i],repeated_p99=repeated_p99,
          checked=sum(h$all_bins),different=sum(h$all_bins[different]),
          max_delta=max(abs(h$repeated-h$plotted)),
          changed_zero=sum(h$all_bins[(h$repeated==0)!=(h$input==0)]),
          input_total=50*sum(a$input*a$readable),fixed_total=50*sum(a$plotted*a$readable),
          T_read=50*sum(a$repeated*a$readable),T_nonN=sum(a$repeated*a$non_n),
          T_auto=50*sum(a$repeated*a$all_bins),T_read_nomask=50*sum(a$repeated*a$manual_removed))
    }
  }
}
tracks <- rbindlist(repeats)
height_map <- rbindlist(transforms)
stopifnot(!anyDuplicated(height_map,by=c("version","track","input")))
saveRDS(height_map,file.path(out,"height_map.rds"))
write_precise(tracks,file.path(out,"repeat_tracks.tsv"))
print(tracks[version=="recorded",.(track,input_p99,fixed_p99,repeated_p99,different,max_delta)])
if (any(tracks[version=="recorded",different]>0L)) {
  print(tracks[version=="recorded" & different>0L])
  stop("Check the control reference and rounding before interpreting a repeat normalization")
}
stopifnot(all(tracks$changed_zero==0L))

# 24zc.3  Separate a change in labels from a change in calibration ----
# Use ratios of arithmetic means across available samples. Exclusion
# retains all four controls and leaves three mutants per mark.
effects <- tracks[,.(n_ctrl=sum(condition=="ctrl"),n_mut=sum(condition=="mut"),
    input=depth_offset(input_total,condition),fixed=depth_offset(fixed_total,condition),
    repeated=depth_offset(T_read,condition),median_repeated=log2(median(T_read[condition=="mut"])/
                                                               median(T_read[condition=="ctrl"])),
    all_autosomes=depth_offset(T_auto,condition),all_nonN=depth_offset(T_nonN,condition),
    unmasked=depth_offset(T_read_nomask,condition)),by=.(version,mark)]
effects[,label_effect:=fixed-fixed[version=="recorded"],by=mark]
effects[,calibration_effect:=repeated-fixed]
effects[,net_change:=repeated-fixed[version=="recorded"],by=mark]
print(effects)
write_precise(effects,file.path(out,"repeat_offsets.tsv"))
cat("Saved hypothetical normalization estimates in",out,"\n")

