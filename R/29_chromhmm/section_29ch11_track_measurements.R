# 29_chromhmm/section_29ch11_track_measurements.R
# How do repeated heatmap windows reweight the same stretch of chromatin?
# Unit    one 50 bp autosomal bin in an adult H2AK119ub, H3K27ac or H3K27me3 track
# Inputs  29ch01 states, 02b signals, 22a labels and 24a track registrations
# Outputs per-chromosome weights and contributions to each state and library
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch11_track_measurements.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/measurements.R")
dest <- file.path(out,"tracks")
weights_path <- file.path(dest,"weights")
dir.create(weights_path,recursive=TRUE,showWarnings=FALSE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
labels <- "22_ubiquitin/tables/labels"
registration <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
library_info <- fread("24_scale/tables/track_totals.tsv",colClasses=list(character=c("old_date","new_date")))
tracks <- library_info[mark %in% c("H2AK119ub","H3K27ac","H3K27me3")]
source_files <- registration[match(tracks$name,track)]
stopifnot(nrow(tracks)==30L,!anyDuplicated(tracks$track),identical(basename(source_files$path),tracks$track))
segments <- fread(file.path(out,"state_segments.tsv.gz"))[autosomal==TRUE]
state_key <- unique(segments[,.(id,state)])
chromosomes <- paste0("chr",1:19)
step <- 50L
radius <- 5000L

# 29ch11.1  Count how many segments and center windows cover the bin ----
# A state segment has zero or one vote per bin. For the heatmap,
# every ±5 kb window contributes, including neighboring windows
# covering the same base. A window is half-open at its right end.
multiplicity <- function(start,end,n_bins) {
  stopifnot(all(start%%step==0L),all(end%%step==0L))
  first <- pmax(0L,pmin(n_bins,start%/%step))
  after <- pmax(0L,pmin(n_bins,end%/%step))
  count <- cumsum(tabulate(first+1L,nbins=n_bins)-tabulate(after+1L,nbins=n_bins))
  stopifnot(min(count)>=0L,sum(count)==sum(after-first))
  count
}
# Keep all autosomal weights. A second index explicitly excludes
# class 7 so that the independent fragment calculation can use either.
state_weights <- function(d,n_bins,readable) {
  seg <- multiplicity(d$start,d$end,n_bins)
  win <- multiplicity(d$mid-radius,d$mid+radius,n_bins)
  stopifnot(max(seg)<=1L)
  covered <- which(win>0L | seg>0L)
  data.table(index=covered,segment=seg[covered],window=win[covered],readable=readable[covered])
}

# 29ch11.2  Start at the first bivalent segment on chromosome 10 ----
# At this point inspect the bin number, whether it belongs to a
# segment, and how many times deepTools uses its signal in the mean.
bivalent <- segments[chrom=="chr10" & id=="S3"]
lab <- readRDS(file.path(labels,"chr10.rds"))$lab
example <- state_weights(bivalent,length(lab),lab<7L)
example[,start:=(index-1L)*step]
ctrl1 <- read_track("chr10","adult_ub_ctrl_all_1",bins)
example[,value:=ctrl1[index]]
example[,contribution:=value*window*readable]
print(head(example[window>1L & segment>0L]))
write_precise(example[start>=bivalent$mid[1]-radius & start<bivalent$mid[1]+radius],
              file.path(dest,"example_chr10.tsv"))

# 29ch11.3  Sum only readable autosomal signal for each state ----
# The same genome-wide denominator enters both the segment and
# repeated-window calculations. It is measured once per library.
by_chromosome <- weights_summary <- list()
for (chr in chromosomes) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  usable <- lab<7L
  n <- length(lab)
  weights <- setNames(lapply(state_key$id,function(name) {
    state_weights(segments[chrom==chr & id==name],n,usable)
  }),state_key$id)
  saveRDS(weights,file.path(weights_path,paste0(chr,".rds")))
  weights_summary[[chr]] <- rbindlist(lapply(weights,function(x) {
    x[,.(segments=sum(segment),window_mass=sum(window),covered_once=sum(window>0L),
         max_multiplicity=max(window),segments_readable=sum(segment[readable]),window_readable=sum(window[readable]))]
  }),idcol="id")
  sums <- list()
  for (i in seq_len(nrow(tracks))) {
    values <- read_track(chr,tracks$name[i],bins)
    stopifnot(length(values)==n)
    missing <- sum(is.na(values))
    values[is.na(values)] <- 0
    total <- sum(values[usable])
    sums[[i]] <- rbindlist(lapply(weights,function(w) {
      pos <- w$index[w$readable]
      x <- values[pos]
      data.table(track=tracks$track[i],total=total,missing=missing,
         seg_sum=sum(x*w$segment[w$readable]),win_sum=sum(x*w$window[w$readable]))
    }),idcol="id")
  }
  by_chromosome[[chr]] <- rbindlist(sums)
  cat(format(Sys.time()),chr,"readable 50 bp bins",sum(usable),"\n")
}
weights_summary <- rbindlist(weights_summary,idcol="chrom")
by_chromosome <- rbindlist(by_chromosome,idcol="chrom")
write_precise(weights_summary,file.path(dest,"weights.tsv"))
write_precise(by_chromosome,file.path(dest,"chromosome_sums.tsv"))

# 29ch11.4  Keep the same inputs with the two H3K27me3 date labels ----
# Chromosome 19 identity ties plotted numbers 1 and 2 to public
# samples 2 and 1 in each genotype. The correction changes the
# date printed beside a value. Neither the track nor its genotype changes.
aggregate <- by_chromosome[,.(readable_total=sum(total),seg_sum=sum(seg_sum),
        win_sum=sum(win_sum),missing=sum(missing)),by=.(track,id)]
aggregate <- merge(aggregate,state_key,by="id")
fields <- tracks[,.(track,genotype,mark,old_date,date=new_date,public_name=after,replicate)]
aggregate <- merge(aggregate,fields,by="track")
print(aggregate[id=="S3" & mark=="H2AK119ub",.(track,readable_total,seg_sum,win_sum)])
write_precise(aggregate,file.path(dest,"library_sums.tsv"))
cat("Saved all weights and signal contributions in",dest,"\n")
