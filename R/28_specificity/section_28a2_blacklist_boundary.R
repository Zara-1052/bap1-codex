# 28_specificity/section_28a2_blacklist_boundary.R
# Could an excluded region on one chromosome change a quiet reference
# on another? Locate out-of-range records before assigning pooled counts.
# Unit: one mask interval, then a displaced 50 bp bin and date.
# Inputs: 28a pooled, chromosome-bounded counts and the laboratory blacklist.
# Outputs: tables/pools/ original concatenated-mask shifts under local,
# chromosome-bounded shifts under corrected, and the affected bin counts.
# Working directory: research/R
# Rscript 28_specificity/section_28a2_blacklist_boundary.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("28_specificity/relative_signal.R")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
out <- file.path(peak_result_dir("28_specificity","tables"),"pools")
mask <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
index <- fread(file.path(out,"bin_index.tsv"))
limits <- fread("04_reference/tables/sequence.tsv")
quiet <- fread(file.path(out,"quiet_counts.tsv"),colClasses=list(character="date"))
corrected <- readRDS(file.path(out,"corrected_dates.rds"))

# 28a2.1  Follow out-of-bounds BED positions into the old global array ----
# The original array indexed the chromosome offset plus the BED bin.
# Without an upper bound, an invalid end can address a later chromosome.
# Keep that historical behavior separate from the clipped result in 28a.
mask[,chrom_size:=limits$length[match(chrom,limits$chrom)]]
outside <- mask[end>chrom_size]
outside[index,on="chrom",offset:=i.offset]
print(outside)
write_precise(outside,file.path(out,"invalid_mask_intervals.tsv"))
displaced <- rbindlist(lapply(seq_len(nrow(outside)),function(i) {
  item <- outside[i]
  boundary <- ceiling(item$chrom_size/50)
  first <- max(boundary,item$start%/%50L)
  last <- (item$end-1L)%/%50L
  if (first>last) return(NULL)
  absolute <- item$offset+seq.int(first,last)
  absolute <- absolute[absolute<sum(index$n)]
  target <- findInterval(absolute,index$offset)
  position <- absolute-index$offset[target]
  data.table(original_chr=item$chrom,original_start=item$start,original_end=item$end,
       chrom=index$chrom[target],bin=position,start=position*50L,end=position*50L+50L)
}))
if (nrow(displaced)) {
  displaced <- unique(displaced,by=c("chrom","bin"))
  evidence <- rbindlist(lapply(unique(displaced$chrom),function(chr) {
    d <- displaced[chrom==chr]
    bins <- readRDS(file.path(out,paste0(chr,".rds")))
    where <- d$bin+1L
    cbind(d,class=class_names[as.integer(bins$lab[where])+1L],
          already_excluded=bins$cre[where] | bins$blacklist[where],
          as.data.table(bins$counts[where,,drop=FALSE]))
  }))
} else evidence <- data.table(chrom=character(),bin=integer(),class=character(),already_excluded=logical())
print(evidence[,.(first=min(start),last=max(end),n=.N),by=.(chrom,class)])
fwrite(evidence,file.path(out,"displaced_bins.tsv"),sep="\t")
saveRDS(displaced,file.path(out,"displaced_bins.rds"))

# 28a2.2  Recreate the original numerators without moving any peaks ----
# A chr5 coordinate provides no basis for excluding a chr6 observation.
# The unambiguous correction clips each mask to its named chromosome.
# This cannot establish the intended source coordinate of a malformed row.
old <- copy(corrected)
changes <- list()
for (ref in c("q01","q0")) {
  valid <- if (ref=="q01") c("quiet_inter","quiet_genic") else "quiet_inter"
  eligible <- evidence[class %in% valid & !already_excluded]
  values <- quiet[reference==ref & exclusion=="both",.(corrected_count=sum(count)),by=.(id,date,genotype)]
  values[,removed:=vapply(id,function(k) sum(eligible[[k]]),numeric(1))]
  values[,historical_count:=corrected_count-removed]
  aligned <- dcast(values,date~genotype,value.var="historical_count")
  stopifnot(identical(aligned$date,old$date))
  estimate <- log2_number((aligned$mut/old$N_mut)/(aligned$ctrl/old$N_ctrl))
  field <- paste0(ref,"_shift")
  old[,(field):=estimate]
  changes[[ref]] <- cbind(reference=ref,values,
         historical_shift=estimate[match(values$date,old$date)],
         corrected_shift=corrected[[field]][match(values$date,old$date)])
}
impacts <- rbindlist(changes)
impacts[,difference:=corrected_shift-historical_shift]
print(impacts[,.(total=sum(removed),largest_change=max(abs(difference))),by=reference])
write_precise(impacts,file.path(out,"mask_effects.tsv"))
write_precise(old,file.path(out,"local_date_shifts.tsv"))
saveRDS(old,file.path(out,"local_dates.rds"))
cat("Saved reconstructed cross-chromosome exclusions separately in",out,"\n")
