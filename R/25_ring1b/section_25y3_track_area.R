# 25_ring1b/section_25y3_track_area.R
# Can the coverage tracks identify a stable core-to-flank ratio in the earlier preparation?
# Unit    One 50 bp bigWig step clipped to a Bap1 window.
# Inputs  Laboratory RING1B BAM coverage tracks, 63b windows and 25x3 counts.
# Outputs 25_ring1b/tables/core/ track_areas.tsv and track_calibration.tsv.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25y3_track_area.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
out <- "25_ring1b/tables"
destination <- file.path(out,"core")
directory <- "/media/rs_256/normalization"
tracks <- sort(Sys.glob(file.path(directory,"sorted_*RING1B*_norm.bw")))
windows <- fread("63_chromatin_identity/tables/windows.tsv")[chrom=="chr14"]
samples <- fread(file.path(out,"libraries.tsv"))
counts <- fread(file.path(out,"direct_core.tsv"))
stopifnot(length(tracks)>0L,nrow(windows)==4L)

# 25y3.1  Include the exact fraction of each overlapping step ----
# Coverage area is in height times bp. Within-track division removes
# a constant multiplier, but neither overlap length nor any PCR copies.
window_areas <- function(path) {
  chrom <- as.data.table(read_bigwig(path,"chr14",min(windows$start),max(windows$end)))
  areas <- vapply(seq_len(nrow(windows)),function(i) {
    bp <- pmax(0L,pmin(chrom$end,windows$end[i])-pmax(chrom$start,windows$start[i]))
    sum(chrom$value*bp)
  },numeric(1L))
  name <- basename(path)
  data.table(file=name,prep=as.integer(sub("^sorted_([0-9]+)_.*","\\1",name)),
     index=as.integer(sub(".*_index_([0-9]+)_.*","\\1",name)),
     genotype=ifelse(grepl("_mut",name),"mut","ctrl"),
     core_cov=areas[windows$region=="core"],flank_cov=sum(areas[windows$region!="core"]))
}
areas <- rbindlist(lapply(tracks,window_areas))
setorder(areas,prep,index)
areas[,ratio:=core_cov/flank_cov]
areas[,ratio_rel_prep_ctrl_mean:=ratio/mean(ratio[genotype=="ctrl"]),by=prep]
print(areas[,!"file"])
write_precise(areas,file.path(destination,"track_areas.tsv"))

# 25y3.2  Which preparations also have direct fragment counts? ----
# Keep the May coverage-only tracks separate from all models with
# the original BAMs. The two May control ratios should agree before
# the coverage alone is used to assign a genotype.
known <- merge(samples[,.(prep,index,genotype=cond,id)],counts,by.x="id",by.y="library")
known[,fragment_ratio:=core_all/flank_all]
comparison <- merge(areas,known,by=c("prep","index","genotype"),all=TRUE)
print(comparison[,.(prep,index,genotype,ratio,fragment_ratio)])
print(comparison[genotype=="ctrl",.(control_fold_range=max(ratio)/min(ratio)),by=prep])
stopifnot(!anyNA(comparison$file),all(is.na(comparison$id)==(comparison$prep==260522)))
write_precise(comparison,file.path(destination,"track_calibration.tsv"))
cat("Saved areas and BAM matches in",destination,"\n")
