# 97_rna_discussion/section_97r05_neighbor_preference.R
# What does the reported 10% preference for CAC-rich neighbors mean?
# Unit    A matched pair of 200 bp segments, then one GST library ratio.
# Inputs  66k1 regional selectors, 66k4 paired sequence and observed track values.
# Outputs 97_rna_discussion/tables/neighbor_{segments.tsv.gz,libraries.tsv,shifts.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r05_neighbor_preference.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/library_ratios.R")
setDTthreads(1L)
input <- "66_noncg/tables"
regions <- "66_noncg/motifs"
out <- "97_rna_discussion/tables"
tracks <- fread(file.path(input,"intratile_tracks.tsv"),colClasses=c(batch="character"))
libraries <- tracks[stage=="adult" & mark=="gst" & role=="primary",.(track,condition,batch,replicate)]
selector <- "emseq_CAother"
width <- 200L

# 1. The upper and lower deciles use the pilot EM-seq change at CAA,
# CAG and CAT. This withholds the CAC and GST changes from selection.
# The sequences fix which member of an eligible tile is CAC-rich.
tiles <- readRDS(file.path(regions,"chosen.rds"))
matches <- readRDS(file.path(input,"motif_matched_pairs.rds"))
selected <- matches[subset=="main" & get(selector)!=0L]
locations <- paste(selected$chr,selected$tile_start)
i <- match(locations,paste(tiles$chr,tiles$start))
stopifnot(!anyNA(i),!anyDuplicated(locations),
          all(tiles[[selector]][i]==selected[[selector]]),all(tiles$row[i]==selected$row))
selected[,group:=ifelse(get(selector)>0L,"high","low")]
selected[,region_change:=tiles$emseq_CAother_diff[i]]
selected[,distance:=abs(CAC_start-CTC_start)]
stopifnot(all(selected$CAC_CG==selected$CTC_CG),
          all(selected$CAC_CAC-selected$CTC_CAC>=3L),
          all(selected$CAC_CAC+selected$CAC_CTC==selected$CTC_CAC+selected$CTC_CTC),
          all(abs(selected$CAC_GC-selected$CTC_GC)/width<=.02),
          all(selected$distance>=2L*width))
print(selected[1:3])
print(selected[,.(tiles=.N,median_separation=median(distance),minimum=min(region_change),
                 maximum=max(region_change)),by=group])
write_precise(selected,file.path(out,"neighbor_segments.tsv.gz"))

# 2. Rejoin each side by chromosome and within-chromosome observation
# index. Check the genomic start independently to guard against a
# shifted order. The R indices start at one and the stored IDs at zero.
signal <- rbindlist(lapply(paste0("chr",1:19),function(ch) {
  x <- readRDS(file.path(regions,paste0(ch,"_observations.rds")))
  id <- x[,.(chr=ch,local_id=seq_len(.N)-1L,start)]
  cbind(id,x[,libraries$track,with=FALSE])
}))
get_side <- function(side) {
  ids <- selected[[paste0(side,"_id")]]
  index <- match(paste(selected$chr,ids),paste(signal$chr,signal$local_id))
  stopifnot(!anyNA(index),all(signal$start[index]==selected[[paste0(side,"_start")]]))
  as.matrix(signal[index,libraries$track,with=FALSE])
}
cac <- get_side("CAC")
ctc <- get_side("CTC")

# 3. Sum signal across each group before taking its ratio. No added
# count is needed here. Subtract low from high within the same library,
# then fit the mutant-control effect while adjusting for preparation.
log_ratio <- function(group) {
  rows <- selected$group==group
  first <- colSums(cac[rows,,drop=FALSE])
  second <- colSums(ctc[rows,,drop=FALSE])
  stopifnot(min(first,second)>0)
  log2(first/second)
}
libraries[,high:=log_ratio("high")]
libraries[,low:=log_ratio("low")]
libraries[,difference:=high-low]
print(libraries)
estimates <- rbindlist(lapply(c("high","low","difference"),function(level) {
  values <- copy(libraries)
  values[,log2ratio:=get(level)]
  cbind(data.table(level),test_library_ratio(values))
}))

# 4. Back-transform the fitted log2 ratio and both confidence limits.
# The last row compares two ratios of ratios, so the percentage is
# relative enrichment of GST signal, not a change in CAC modification.
estimates[,change_percent:=100*(2^diff_log2ratio-1)]
estimates[,low_percent:=100*(2^ci95_low-1)]
estimates[,high_percent:=100*(2^ci95_high-1)]
print(estimates[,.(level,diff_log2ratio,change_percent,low_percent,high_percent)])
write_precise(libraries,file.path(out,"neighbor_libraries.tsv"))
write_precise(estimates,file.path(out,"neighbor_shifts.tsv"))
cat("Saved the matched sequence comparison for",nrow(selected),"tiles in",out,"\n")
