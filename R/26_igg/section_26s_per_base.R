# 26_igg/section_26s_per_base.R
# Does a base-by-base sum recover the same 50 bp signal as the
# integral of the BigWig intervals? This reproduces the second audit.
# Unit: one base in a 50 bp autosomal bin, including the last partial bin.
# Inputs: both IgGnegCtrl tracks and the size of the 22a label arrays.
# Outputs: tables/per_base/ independently measured bin sums and totals.
# Working directory: research/R
# Rscript 26_igg/section_26s_per_base.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
tracks <- igg_paths()
labels <- "22_ubiquitin/tables/labels"
out <- "26_igg/tables/per_base"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins_per_block <- 100000L
width <- 50L
totals <- list()

# 26s.1  Read the values themselves in bounded blocks ----
# Treat missing bases and the terminal padding as zero, then sum
# consecutive 50 bp columns. Save integer areas only after checking
# the measured values are integral and finite.
for (name in names(tracks)) {
  bw <- bw_reader$open(tracks[[name]])
  for (chr in mouse_autosomes) {
    seq_length <- reticulate::py_to_r(bw$chroms(chr))
    n <- length(readRDS(file.path(labels,paste0(chr,".rds")))$lab)
    stopifnot(n==ceiling(seq_length/width))
    area <- integer(n)
    missing <- 0
    for (begin in seq.int(0L,n-1L,by=bins_per_block)) {
      end <- min(n,begin+bins_per_block)
      left <- begin*width
      right <- min(seq_length,end*width)
      bases <- as.numeric(reticulate::py_to_r(bw$values(chr,as.integer(left),as.integer(right),numpy=TRUE)))
      stopifnot(length(bases)==right-left)
      missing <- missing+sum(is.na(bases))
      bases[is.na(bases)] <- 0
      if (end*width>right) bases <- c(bases,rep(0,end*width-right))
      block <- colSums(matrix(bases,nrow=width))
      stopifnot(length(block)==end-begin,all(is.finite(block)),all(block==round(block)))
      area[(begin+1L):end] <- as.integer(block)
    }
    key <- paste(name,chr,sep="_")
    saveRDS(area,file.path(out,paste0(key,".rds")))
    totals[[key]] <- data.table(track=name,chrom=chr,bins=n,bases=seq_length,
                        missing_bases=missing,padding=n*width-seq_length,total=sum(area))
    cat(format(Sys.time()),name,chr,sum(area),"signal × bp\n")
  }
  bw$close()
}
d <- rbindlist(totals)
print(d[,.(bins=sum(bins),bp=sum(as.numeric(bases)),value_bp=sum(as.numeric(total))),by=track])
write_precise(d,file.path(out,"totals.tsv"))
cat("Saved direct base sums in",out,"\n")
