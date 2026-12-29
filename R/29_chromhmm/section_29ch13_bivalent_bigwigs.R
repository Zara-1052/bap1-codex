# 29_chromhmm/section_29ch13_bivalent_bigwigs.R
# What does a direct BigWig query give in bivalent H2AK119ub segments?
# Unit    one autosomal state-3 segment in one of 12 adult BigWigs
# Inputs  29ch01 states, 24a old and corrected readable totals and the original plotting files
# Outputs direct segment integrals and sensitivity to a gap or an earlier denominator
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch13_bivalent_bigwigs.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dest <- file.path(out,"tracks")
# Historical totals can exceed 2^31. Preserve the fractional
# numerator by reading those integer-valued totals as doubles.
output <- fread("24_scale/tables/track_totals.tsv",integer64="double")[mark=="H2AK119ub"]
samples <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[match(output$name,track)]
segments <- fread(file.path(out,"state_segments.tsv.gz"))[id=="S3" & autosomal==TRUE]
stopifnot(nrow(output)==12L,identical(output$track,basename(samples$path)))

# 29ch13.1  Keep gaps distinct from explicit zero heights ----
# The direct check in the earlier review multiplied a segment's
# BigWig mean by its entire width, using zero for an empty query.
# The mean counts only bases represented by a run. Reconstruct
# both that quantity and the integral that gives gaps zero weight.
mean_over_runs <- function(path,chr,d) {
  size_bp <- GenomeInfoDb::seqlengths(rtracklayer::BigWigFile(path))[[chr]]
  span <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size_bp))
  native <- rtracklayer::import.bw(path,which=span)
  runs <- data.table(start=IRanges::start(native)-1L,end=IRanges::end(native),value=native$score)
  n <- ceiling(size_bp/50)
  stopifnot(all(runs$start%%50L==0L),all(runs$end%%50L==0L | runs$end==size_bp))
  size <- (runs$end-1L)%/%50L+1L-runs$start%/%50L
  signal <- rep(NA_real_,n)
  signal[rep(runs$start%/%50L,size)+sequence(size)] <- rep(runs$value,size)
  first <- d$start%/%50L
  last <- d$end%/%50L
  stopifnot(all(d$start%%50L==0L & d$end%%50L==0L))
  represented <- c(0L,cumsum(!is.na(signal)))
  observed <- 50*(represented[last+1L]-represented[first+1L])
  signal[is.na(signal)] <- 0
  integral <- c(0,cumsum(signal*50))
  area <- integral[last+1L]-integral[first+1L]
  span <- d$end-d$start
  average <- fifelse(observed>0,area/observed,0)
  data.table(row=d$row,chrom=chr,bp=span,observed=observed,area=area,
             mean_times_width=average*span)
}

# 29ch13.2  Include every segment regardless of class 7 ----
# This route changes the numerator's mask relative to 29ch11.
# Both the original and revised readable totals serve as denominators.
pieces <- list()
for (i in seq_len(nrow(samples))) {
  by_chr <- lapply(unique(segments$chrom),function(chr) {
    mean_over_runs(samples$path[i],chr,segments[chrom==chr])
  })
  pieces[[output$track[i]]] <- rbindlist(by_chr)
  cat(format(Sys.time()),output$track[i],"unrepresented bases",
       pieces[[output$track[i]]][,sum(bp-observed)],"\n")
}
measured <- rbindlist(pieces,idcol="track")
totals <- measured[,.(s3=sum(mean_times_width),actual_area=sum(area),
                      gap_bp=sum(bp-observed),empty=sum(observed==0)),by=track]
totals <- merge(totals,output[,.(track,genotype,old_total,readable_total)],by="track")
print(totals)

# 29ch13.3  Separate the effects of the mean and denominator choices ----
ratio <- function(x) log2(mean(x[totals$genotype=="mut"])/mean(x[totals$genotype=="ctrl"]))
effect <- totals[,.(lab=ratio(s3),depth_earlier=ratio(s3/old_total),depth=ratio(s3/readable_total),
          area_lab=ratio(actual_area),area_depth=ratio(actual_area/readable_total))]
print(effect)
write_precise(measured,file.path(dest,"bigwig_segments.tsv.gz"))
write_precise(totals,file.path(dest,"bigwig_totals.tsv"))
write_precise(effect,file.path(dest,"bigwig_effects.tsv"))
cat("Saved direct BigWig measurements in",dest,"\n")
