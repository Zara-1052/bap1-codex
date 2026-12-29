# 29_parmar_method/section_29pm03_length_scaled_signal.R
# How does the plotted H2AK119ub signal enter one region's estimate?
# Unit    one 50 bp height, then one BED row in a library
# Inputs  29pm01, adult BigWigs, 22a readability and the lab's manual BED mask
# Outputs measurements.rds, totals and exclusion rows, first peak in control 1
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm03_length_scaled_signal.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("22_ubiquitin/bin_annotations.R")
source("29_parmar_method/length_scaling.R")
libraries <- fread(file.path(out,"libraries.tsv"),colClasses=list(character="date"))
regions <- fread(file.path(out,"regions.tsv.gz"))
labels <- "22_ubiquitin/tables/labels"
mask_path <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
            "mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")
mask <- fread(mask_path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
workers <- as.integer(Sys.getenv("BAP1_PARMAR_WORKERS","1"))
grid_names <- c("precise","mat","tab","left","right","mat_first","mat_last")

# 29pm03.1  Follow the first peak from BED edges to the sum of 2,000 means ----
# Scaling assigns bins across the full span. Adjacent scaled bins
# can differ by one base. For a short gene some bases are reused.
region <- regions[set=="me3late" & row==1L]
path <- libraries$plotted[1L]
sizes <- GenomeInfoDb::seqlengths(rtracklayer::BigWigFile(path))
control <- signal_grid(path,region$chrom,sizes[[region$chrom]])
left <- region$start+floor((0:1999)*(region$width/2000))
right <- pmax(c(left[-1L],region$end),left+1)
first_peak <- data.table(bin=1:2000,left=left,right=right,
                 height=scaled_bins(control,region$start,region$end))
print(head(first_peak))
print(first_peak[,.(length_scaled_sum=sum(height),mean=mean(height),
             mean_per_base=weighted.mean(height,right-left))])
write_precise(first_peak,file.path(out,"example_bins.tsv"))

# 29pm03.2  Recover the same measurements on all 12 plotted tracks ----
# When the chromosome is absent, the scaled sum is zero but the
# independent mean is missing. A single track-wide prefix allows
# the latter to weight each observed base equally. H2AK119ub in
# the four May 2025 input tracks enters only the scale check.
measure_library <- function(i) {
  sample <- libraries[i]
  file <- sample$plotted
  sizes <- GenomeInfoDb::seqlengths(rtracklayer::BigWigFile(file))
  available <- regions$chrom %in% names(sizes)
  ends <- sizes[regions$chrom[available]]
  stopifnot(all(regions$end[available]<=ends))
  scaled <- matrix(0,nrow(regions),length(grid_names),dimnames=list(NULL,grid_names))
  means <- rep(NA_real_,nrow(regions))
  total <- histograms <- list()
  chromosomes <- intersect(names(sizes),union(c(mouse_autosomes,"chrX"),regions$chrom))
  for (chr in chromosomes) {
    x <- signal_grid(file,chr,sizes[[chr]])
    rows <- which(regions$chrom==chr)
    if (length(rows)) {
      area <- integrate_grid(x)
      means[rows] <- (area(regions$end[rows])-area(regions$start[rows]))/regions$width[rows]
      scaled[rows,] <- t(vapply(rows,function(j) {
        scaled_signal(x,regions$start[j],regions$end[j])
      },numeric(length(grid_names))))
    }
    if (!chr %in% c(mouse_autosomes,"chrX")) next

    # Track totals use 50 bases for the terminal partial bin, as in
    # the audit. The exclusion BED affects the percentile only. The
    # readable total excludes class 7 in the chapter 22 partition.
    exclude <- mask[chrom==chr]
    if (chr!="chrX") readable <- readRDS(file.path(labels,paste0(chr,".rds")))$lab!=7L
    signals <- list(percentile=x)
    if (sample$date=="2025-05-14") signals$rpkm_input <- signal_grid(sample$input,chr,sizes[[chr]])
    for (kind in names(signals)) {
      v <- signals[[kind]]
      id <- paste(kind,chr)
      h <- unmasked_heights(v,exclude)
      h[,source:=kind]
      histograms[[id]] <- h
      if (chr=="chrX") next
      stopifnot(length(readable)==length(v))
      total[[id]] <- data.table(lib=sample$lib,source=kind,chrom=chr,n_bins=length(v),
         T_all=50*sum(v),T_readable=50*sum(v[readable]))
    }
  }
  chromosomes <- rbindlist(total)
  frequencies <- rbindlist(histograms)[,.(n=sum(n)),by=.(source,height)]
  percentiles <- frequencies[,.(p99_nonzero=percentile_99(.SD)),by=source]
  totals <- chromosomes[,.(T_all=sum(T_all),T_readable=sum(T_readable)),by=.(source,lib)]
  totals <- merge(totals,percentiles,by="source")
  cat(format(Sys.time()),sample$lib,"measured",sum(available),"rows\n")
  list(scaled=scaled,means=means,totals=totals,by_chrom=chromosomes,heights=frequencies)
}
measurements <- parallel::mclapply(seq_len(nrow(libraries)),measure_library,mc.cores=workers)
names(measurements) <- libraries$lib
failed <- vapply(measurements,function(x) is.null(x) || inherits(x,"try-error"),TRUE)
if (any(failed)) {
  print(measurements[failed])
  stop("Check BigWig input for ",paste(names(measurements)[failed],collapse=", "))
}

# 29pm03.3  Mark skipped BED records before forming model inputs ----
matrices <- setNames(lapply(grid_names,function(k) {
  vapply(measurements,function(m) m$scaled[,k],numeric(nrow(regions)))
}),grid_names)
matrices$mean <- vapply(measurements,"[[",numeric(nrow(regions)),"means")
regions[,presence:=rowSums(!is.na(matrices$mean))]
regions[,keep:=rowSums(matrices$precise)>0]
regions[,keep_mean:=!is.na(matrices$mean[,1]) & rowSums(matrices$mean>0,na.rm=TRUE)>0]
regions[,reason:=fifelse(keep,"measured",fifelse(presence==0,"no chromosome","all zero"))]
print(regions[,.(input=.N,kept=sum(keep),independent=sum(keep_mean)),by=.(set,location)])
print(regions[,.(input=.N,kept=sum(keep)),by=.(set,chunk)])
print(head(regions[keep==FALSE]))
print(regions[keep!=keep_mean])
saveRDS(matrices,file.path(out,"measurements.rds"))
write_precise(regions,file.path(out,"eligibility.tsv.gz"))
for (panel in unique(regions$set)) {
  i <- which(regions$set==panel & regions$keep)
  values <- as.data.table(matrices$precise[i,])
  setnames(values,libraries$label)
  write_precise(cbind(regions[i,.(chrom,start,end)],values),file.path(out,paste0(panel,"_parmar_sums.tsv.gz")))
  i <- which(regions$set==panel)
  write_precise(cbind(regions[i,.(chrom,start,end)],as.data.table(matrices$mean[i,])),
                 file.path(out,paste0(panel,"_region_means.tsv.gz")))
}

# 29pm03.4  Preserve the denominators and their genomic contributions ----
totals <- rbindlist(lapply(measurements,"[[","totals"))
print(totals)
write_precise(totals,file.path(out,"track_totals.tsv"))
write_precise(rbindlist(lapply(measurements,"[[","by_chrom")),file.path(out,"chromosome_totals.tsv"))
write_precise(rbindlist(lapply(measurements,"[[","heights"),idcol="lib"),file.path(out,"positive_heights.tsv.gz"))
cat("Saved scaled and per-base H2AK119ub measurements in",out,"\n")
