# 29_chromhmm/section_29ch17_match_current_tracks.R
# Which heatmap rows can be reproduced from today's files under the same sample labels?
# Unit    one autosomal segment, matrix version, sample and window size
# Inputs  29ch02 row profiles, 29ch01 segments and 02b fifty-base tracks
# Outputs direct track means, per-matrix correspondence counts and largest residual examples
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch17_match_current_tracks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/measurements.R")
segments <- fread(file.path(out,"state_segments.tsv.gz"))[autosomal==TRUE]
meta <- fread(file.path(out,"matrix_libraries.tsv"))
info <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
labels <- unique(meta$label)
tracks <- info[match(paste0(labels,".bw"),basename(path))]
stopifnot(identical(basename(tracks$path),paste0(labels,".bw")))
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
dest <- file.path(out,"tracks")
tolerance <- 1e-10

# 29ch17.1  Predict both means on the exact physical grid ----
# The state centers and window endpoints are multiples of 50.
# Each 50 bp value supplies five identical 10 bp values. The
# original compressed matrix rounds those heights to six decimal
# places. Integrate the rounded values as integer millionths.
direct_mean <- function(prefix,mid,radius) {
  start <- mid-radius
  end <- mid+radius
  stopifnot(all(start%%50L==0L),all(end%%50L==0L))
  n <- length(prefix)-1L
  before <- pmax(0L,pmin(start%/%50L,n))
  through <- pmax(0L,pmin(end%/%50L,n))
  (prefix[through+1L]-prefix[before+1L])/(2*radius/50)/1e6
}
window <- centre <- matrix(NA_real_,nrow(segments),length(labels),dimnames=list(NULL,labels))
for (k in 1:19) {
  chr <- paste0("chr",k)
  i <- which(segments$chrom==chr)
  for (j in seq_len(nrow(tracks))) {
    signal <- read_track(chr,tracks$track[j],bins)
    signal[is.na(signal)] <- 0
    prefix <- c(0,cumsum(round(signal*1e6)))
    stopifnot(max(prefix)<2^53)
    window[i,j] <- direct_mean(prefix,segments$mid[i],5000L)
    centre[i,j] <- direct_mean(prefix,segments$mid[i],500L)
  }
  cat(format(Sys.time()),chr,length(i),"autosomal segments\n")
}
predicted <- list(window=window,centre=centre,keys=segments[,.(id,row,chrom,start,end)])
saveRDS(predicted,file.path(dest,"predicted_profiles.rds"))

# 29ch17.2  Compare measurements under each supplied label ----
# Matching two summaries does not establish read identity. A
# discrepancy in either summary rules out exact agreement of all
# bins. Keep the worst example for direct inspection in the matrix.
checks <- list()
for (file in unique(meta$matrix)) {
  version <- meta[matrix==file]
  state_id <- unique(version$id)
  path <- file.path(out,"heatmaps",sub("[.]gz$",".rds",file))
  observed <- readRDS(path)
  rows <- which(segments$id==state_id)
  index <- match(segments$row[rows],observed$keys$bed_row)
  stopifnot(!anyNA(index),all(segments$chrom[rows]==observed$keys$chrom[index]),
       all(segments$start[rows]==observed$keys$start[index]),all(segments$end[rows]==observed$keys$end[index]))
  for (region in c("window","centre")) {
    for (name in version$label) {
      reference <- predicted[[region]][rows,name]
      value <- observed[[region]][index,name]
      delta <- abs(value-reference)
      worst <- which.max(delta)
      key <- paste(file,region,name)
      checks[[key]] <- data.table(matrix=file,id=state_id,region=region,label=name,n=length(rows),
          different=sum(delta>tolerance),max_abs=max(delta),median_abs=median(delta),
          bed_row=segments$row[rows[worst]],measured=value[worst],current=reference[worst])
    }
  }
}
matches <- rbindlist(checks)
summary <- matches[,.(animals=.N,rows=sum(n),disagree=sum(different),worst=max(max_abs)),
                        by=.(matrix,region)]
print(summary[region=="window"])
print(head(matches[order(-max_abs)]))
write_precise(matches,file.path(dest,"current_matches.tsv"))
write_precise(summary,file.path(dest,"matrix_matches.tsv"))
cat("Saved matrix-to-track correspondence in",dest,"\n")
