# 29_specificity/section_29sp12_native_peak_support.R
# Are the RNA-poor signals also called as peaks by the native H3K36me3 analysis?
# Unit    one rounded 4 kb window with direct RNA counts, per-library SEACR intersections and DiffBind centers
# Inputs  29sp09 and 11 windows, 29k01 H3K36me3 DiffBind counts, laboratory SEACR BEDs
# Outputs 29_specificity/tables/ specificity_peak_files.tsv, specificity_strict_regions.tsv.gz and per-peak overlaps
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp12_native_peak_support.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
base <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/peaks/H3K36me3/seacr")
profiles <- as.data.table(tsv_decimal(file.path(out,"laas_all_regions.tsv.gz")))
rna <- fread(file.path(out,"quiet_rna_counts.tsv.gz"))
peaks <- fread("29_k36/tables/k36me3_dba.tsv.gz")
filters <- c("any","primary","unique","mapq30","spliced")

# 29sp12.1  Preserve local RNA evidence at all six nominated groups ----
d <- profiles[quiet | expressed_3 | expressed_5 | both | new_only | ring_only]
d[,key:=paste(landmark,part,sep="_")]
pooled <- rna[,lapply(.SD,sum),by=key,.SDcols=filters]
stopifnot(!anyDuplicated(d$key),setequal(d$key,pooled$key))
i <- match(d$key,pooled$key)
d <- cbind(d,pooled[i,..filters])
stopifnot(all(d[quiet==TRUE,n_read_max]==0L))
print(d[quiet==TRUE,.(n=.N,no_unique=sum(unique==0),no_record=sum(any==0))])

# 29sp12.2  Ask whether any part of each SEACR interval intersects ----
# An IP library with two overlapping calls still contributes
# only one to the window's replicate support.
records <- support <- list()
for (gt in c("ctrl","mut")) {
  ids <- profile_ids("k36me3",gt)
  hits <- matrix(FALSE,nrow(d),length(ids))
  for (j in seq_along(ids)) {
    row <- adult[track==ids[j]]
    file <- sub("^sorted_","",row$relative)
    path <- file.path(base,sub(".bam_norm_rnorm.bw","_treat.stringent.sort_subtracted.bed",file,fixed=TRUE))
    bed <- read_intervals(path)
    hits[,j] <- touching(d,bed)>0L
    records[[ids[j]]] <- data.table(gt,rep=j,path,bytes=file.size(path),n=nrow(bed),sha256=fingerprint(path))
    support[[ids[j]]] <- data.table(track=ids[j],region=d$key,hit=hits[,j])
  }
  d[,(paste0(gt,"_peaks")):=rowSums(hits)]
}
write_precise(rbindlist(records),file.path(out,"specificity_peak_files.tsv"))
write_precise(rbindlist(support),file.path(out,"seacr_membership.tsv.gz"))

# 29sp12.3  A DiffBind center must fall inside the window ----
# This source took floor((start + end) / 2) of the stored
# interval. Keep each overlapping summit and sum its mean
# count across the six relevant replicate columns.
center <- peaks[,.(chrom,start=(start+end)%/%2L)]
center[,end:=start+1L]
overlap <- matches(d,center)
d[,n_k36me3_summits:=tabulate(overlap$i,nbins=nrow(d))]
for (gt in c("ctrl","mut")) {
   columns <- grep(gt,names(peaks),value=TRUE)
   stopifnot(length(columns)==6L)
   signal <- rowMeans(peaks[,..columns])
   combined <- rowsum(signal[overlap$j],overlap$i)
   total <- numeric(nrow(d))
   total[as.integer(rownames(combined))] <- combined[,1]
   d[,(paste0(gt,"_dba_sum")):=total]
}
print(d[quiet & both_upper_quartile,.(n=.N,in_two=sum(ctrl_peaks>=2),at_center=sum(n_k36me3_summits>0))])
write_precise(cbind(region=d$key[overlap$i],peak_index=overlap$j,center[overlap$j]),
              file.path(out,"dba_intersections.tsv.gz"))
write_precise(d,file.path(out,"specificity_strict_regions.tsv.gz"))
cat("Saved",nrow(d),"regions and",nrow(overlap),"summit intersections in",out,"\n")
