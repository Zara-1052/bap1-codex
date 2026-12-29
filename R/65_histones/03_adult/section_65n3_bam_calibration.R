# 65_histones/03_adult/section_65n3_bam_calibration.R
# Do retained laboratory alignments recover SEACR column 5 using
# all proper fragments or only those below 120 bp?
# Unit    A sampled peak in one original RING1B or P12 H2AK119ub BAM.
# Inputs  Four indexed BAMs, their six-column BEDs and 65n2 calibration draws.
# Outputs 65_histones/03_adult/tables/{bam_draws,bam_heights,bam_summary,
#         calibration_height,calibration_summary}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n3_bam_calibration.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicRanges)})
source("shared/precision.R")
source("shared/formats.R")
source("65_histones/03_adult/seacr_pileup.R")
out <- "65_histones/03_adult/tables"
sheet_dir <- "/data2/rs_256/workdir/DPA/samplesheets"
files <- c("Ring1B_instance.csv","P12_K119ubsamples_instance.csv")
requested <- list(c("ctrl2","mut1"),c("ctrl1","mut3"))
calibration <- read.delim(file.path(out,"calibration_peaks.tsv"))
data.table::setDTthreads(1L)
python <- reticulate::import_builtins(convert=FALSE)
stream <- reticulate::import("random",convert=FALSE)$Random(11L)

# 1. Keep the original sheet order and consume one continuous stream
# of draws. This earlier test excluded chrM but allowed other contigs,
# and sampled full intervals without first merging signal records.
jobs <- do.call(rbind,lapply(seq_along(files),function(i) {
  d <- read.csv(file.path(sheet_dir,files[i]),fileEncoding="UTF-8-BOM")
  d <- d[d$SampleID %in% requested[[i]],]
  data.frame(sheet=files[i],sid=d$SampleID,bam=trimws(d$bamReads),peaks=trimws(d$Peaks))
}))
stopifnot(nrow(jobs)==4L,all(file.exists(jobs$bam)),all(file.exists(jobs$peaks)))
draw <- function(job) {
  d <- data.table::fread(job$peaks,header=FALSE,sep="\t",data.table=FALSE,
                        select=1:5,col.names=c("chrom","start","end","auc","mx"))
  d$line <- seq_len(nrow(d))-1L
  d <- d[d$chrom!="chrM",]
  n <- as.integer(min(nrow(d),300L))
  index <- reticulate::py_to_r(stream$sample(python$range(nrow(d)),n))
  data.frame(sheet=job$sheet,sid=job$sid,draw=seq_len(n)-1L,d[index+1L,])
}
draws <- do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) draw(jobs[i,])))
print(head(draws))
write_precise(draws,file.path(out,"bam_draws.tsv"))

# 2. Read one positive insert length per mapped proper pair with
# both mates mapped. The original BAM query begins 1 kb upstream.
# Both ends of a clipped window can share an integer coordinate.
# Equal-position ends are removed before starts contribute.
scan_heights <- function(job,d) {
  header <- scanBamHeader(job$bam)[[1]]$targets
  d$in_bam <- d$chrom %in% names(header)
  d <- d[d$in_bam,]
  lo <- pmax(0L,pmin(d$start,d$rs)-1000L)
  hi <- pmax(d$end,d$re)
  query <- GRanges(d$chrom,IRanges(lo+1L,hi))
  flags <- scanBamFlag(isUnmappedQuery=FALSE,hasUnmappedMate=FALSE,isProperPair=TRUE)
  reads <- scanBam(job$bam,param=ScanBamParam(which=query,flag=flags,what=c("pos","isize")))
  # Rsamtools groups ranges by chromosome. Rejoin the returned
  # reads by their full one-based query key before scoring each draw.
  query_key <- paste0(d$chrom,":",lo+1L,"-",hi)
  stopifnot(!anyDuplicated(query_key),!anyDuplicated(names(reads)),setequal(query_key,names(reads)))
  reads <- reads[match(query_key,names(reads))]
  stopifnot(identical(names(reads),query_key))
  heights <- lapply(seq_along(reads),function(i) {
    read <- reads[[i]]
    include <- !is.na(read$isize) & read$isize>0L
    left <- read$pos[include]-1L
    size <- read$isize[include]
    small <- size<120L
    all <- point_max(left,left+size,d$rs[i],d$re[i])
    short <- point_max(left[small],(left+size)[small],d$rs[i],d$re[i])
    data.frame(pairs=length(size),small_pairs=sum(small),all,lt120=short)
  })
  cbind(d,do.call(rbind,heights))
}
whole <- lapply(seq_len(nrow(jobs)),function(i) {
  job <- jobs[i,]
  d <- draws[draws$sheet==job$sheet & draws$sid==job$sid,]
  d$rs <- d$start
  d$re <- d$end
  scan_heights(job,d)
})
full <- do.call(rbind,whole)
write_precise(full,file.path(out,"bam_heights.tsv"))
describe <- function(d) {
  positive <- d$mx!=0
  data.frame(sheet=d$sheet[1],sid=d$sid[1],peaks_tested=nrow(d),
      exact_match_all_fragments=sum(d$all==round(d$mx)),exact_match_lt120=sum(d$lt120==round(d$mx)),
      median_ratio_all=median(d$all[positive]/d$mx[positive]),
      median_ratio_lt120=median(d$lt120[positive]/d$mx[positive]))
}
summary <- do.call(rbind,lapply(whole,describe))
print(summary)
write_precise(summary,file.path(out,"bam_summary.tsv"))

# 3. The second P12 check used only the reported maximum window and
# divided column 5 by the observed height, reversing the earlier ratio.
# Because the two samples differ, exact-match totals need not coincide.
early <- jobs[jobs$sheet==files[2],]
high <- do.call(rbind,lapply(seq_len(nrow(early)),function(i) {
  d <- calibration[calibration$sid==early$sid[i] & calibration$tested,]
  scan_heights(early[i,],d)
}))
write_precise(high,file.path(out,"calibration_height.tsv"))
calibrate <- function(d,field,variant) {
  value <- d[[field]]
  ratio <- d$maxsig[value>0]/value[value>0]
  data.frame(sample=paste0("P12_H2AK119ub_",d$sid[1]),variant,n=nrow(d),
      n_pos=length(ratio),exact=sum(d$maxsig==value),within10=sum(abs(value-d$maxsig)<=.1*d$maxsig),
      median_ratio=median(ratio),sd_log2=if (length(ratio)>2) sd(log2(ratio)) else NA_real_)
}
results <- do.call(rbind,lapply(split(high,high$sid),function(d)
  rbind(calibrate(d,"all","all_dup"),calibrate(d,"lt120","lt120_dup"))))
print(results)
write_precise(results,file.path(out,"calibration_summary.tsv"))
cat("Saved",nrow(full),"full-peak and",nrow(high),"peak-region measurements in",out,"\n")
