# 24_consumers/section_24ab_proxy_totals.R
# Do single-file proxy tracks have comparable nonzero signal distributions?
# Unit is a native BigWig interval, then a control and mutant track pair.
# Inputs are the two synchronized proxy directories, two numbered pairs
# and the original mm10 chromosome lengths in 24q.
# Outputs are tables/merged_signals.tsv, merged_p99.tsv and proxy_blocks.tsv.
# Working directory is research/R
# Rscript 24_consumers/section_24ab_proxy_totals.R

library(data.table)
setDTthreads(1L)
source("24_offsets/height_distributions.R")
source("shared/measurements.R")
out <- "24_consumers/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
directories <- c(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"sdsc/bigwigs"),
                 "/data2/rs_256/hic/ref_bigwigs")
plots <- "/data/rs_256/genomewide_plots"
sizes <- fread("24_offsets/tables/mask_counts.tsv")
numbered <- file.path(plots,c("H2AK119ubCtrl1.bw","H2AK119ubMut1.bw","ATACctrl1.bw","ATACmut1.bw"))

# 24ab.1  Choose signal tracks, omitting derived differences and PC1 ----
files <- unlist(lapply(directories,function(d) list.files(d,pattern="[.]bw$",full.names=TRUE)))
exclude <- grepl("PC1|dK27me3|DNAmethylation|^RNA|^CTCF[.]bw$",basename(files))
print(basename(files[exclude]))
merged <- files[!exclude]
mutant <- c(files[grepl("[Mm]ut",basename(files)) & !grepl("PC1|RNA|DNAmethylation",basename(files))],
            numbered[c(2L,4L)])
control <- gsub("mut","ctrl",gsub("Mut","Ctrl",mutant,fixed=TRUE),fixed=TRUE)
pairs <- data.table(ctrl=control,mut=mutant)[file.exists(ctrl)]
requests <- unique(c(merged,pairs$ctrl,pairs$mut))
# Identical copies can share a decoding step only after a full-byte check.
registry <- data.table(path=requests,md5=unname(tools::md5sum(requests)))
stopifnot(!anyNA(registry))
registry[,source_file:=path[1L],by=md5]
write_precise(registry,file.path(out,"proxy_bytes.tsv"))

# 24ab.2  Integrate actual bases, then approximate the positive-bin p99 ----
# Count every run touching a 50 bp bin. This historical diagnostic takes
# the first weighted CDF value at 0.99 and omits the manual mask. The lab
# rule in 24r keeps zero-height bins if a different replicate has signal.
measure_proxy <- function(path,sizes) {
  lengths <- GenomeInfoDb::seqlengths(rtracklayer::BigWigFile(path))
  blocks <- distributions <- list()
  for (chr in intersect(sizes$chrom,names(lengths))) {
    bp <- sizes[chrom==chr,length]
    stopifnot(lengths[[chr]]==bp)
    x <- read_signal_runs(path,chr,bp)
    width <- x$end-x$start
    count <- ceiling(x$end/50)-floor(x$start/50)
    blocks[[chr]] <- data.table(chrom=chr,total=sum(width*x$height),
           native=sum(float32(width*x$height)),positive_bins=sum(count[x$height>0]))
    x[,bins:=count]
    distributions[[chr]] <- x[height>0,.(n=sum(bins)),by=height]
  }
  h <- rbindlist(distributions)[,.(n=sum(n)),by=height][order(height)]
  position <- which(cumsum(h$n)/sum(h$n)>=.99)[1L]
  list(totals=rbindlist(blocks),p99=h$height[position])
}
results <- list()
for (input in unique(registry$source_file)) {
  result <- measure_proxy(input,sizes)
  results[[input]] <- result$totals
  registry[source_file==input,nonzero_p99:=result$p99]
  cat(basename(input),result$p99,"at the positive-bin 99th percentile\n")
}
blocks <- rbindlist(results,idcol="source_file")
write_precise(blocks,file.path(out,"proxy_blocks.tsv"))
integrated <- blocks[chrom!="chrX",.(autosomal_total=sum(total),native_total=sum(native)),by=source_file]
registry <- integrated[registry,on="source_file"]
registry[,track:=file.path(basename(dirname(path)),basename(path))]
registry[,source:=ifelse(path %in% merged,"bigwig","numbered_reference")]
write_precise(registry,file.path(out,"merged_signals.tsv"))
pairs[,p99_ctrl:=registry$nonzero_p99[match(ctrl,registry$path)]]
pairs[,p99_mut:=registry$nonzero_p99[match(mut,registry$path)]]
pairs[,log2_mut_over_ctrl:=log2(p99_mut/p99_ctrl)]
stopifnot(!anyNA(pairs))
print(pairs[,.(control=basename(ctrl),p99_ctrl,p99_mut,log2_mut_over_ctrl)])
write_precise(pairs,file.path(out,"merged_p99.tsv"))
cat("Saved",nrow(pairs),"nonzero comparisons in",out,"\n")

