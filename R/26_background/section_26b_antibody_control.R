# 26_background/section_26b_antibody_control.R
# Is coverage from the earlier IgG controls uniform over readable territory?
# Unit: a 50 bp control-class bin, then a whole library and 1 Mb window.
# Inputs: two earlier IgG BigWigs, 22a class labels and 25a Hox spans.
# Outputs: tables/igg/ class and peak-overlay integrals, Hox, and quiet
# signal in every megabase. The later IgG controls form a separate study.
# Working directory: research/R
# Rscript 26_background/section_26b_antibody_control.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
folder <- "/media/rs_256/anjali_tests/pearson_corr"
tracks <- c(ctrl="IgG_aligned_reads_ctrl.bw",mut="IgG_aligned_reads_mut.bw")
out <- file.path(peak_result_dir("26_background","tables"),"igg")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
regions <- fread("25_assays/tables/hox_clusters.tsv")
labels <- file.path(overlay_root,"labels")
mb_bins <- 20000L

# 26b.1  Weight each run by its actual overlap in bp ----
# The historical tracks need not have been generated from the same
# animals or filtering rules as the paired data. Use their file labels.
# Missing intervals contribute zero. Several runs may share a bin.
weighted_bins <- function(path,chr,n) {
  object <- rtracklayer::BigWigFile(path)
  size <- GenomeInfoDb::seqlengths(object)[chr]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  x <- rtracklayer::import.bw(object,which=region)
  start <- IRanges::start(x)-1L
  end <- IRanges::end(x)
  first <- start%/%50L
  width <- (end-1L)%/%50L+1L-first
  b <- rep(first,width)+sequence(width)-1L
  left <- pmax(rep(start,width),50L*b)
  right <- pmin(rep(end,width),50L*(b+1L))
  signal <- rep(x$score,width)*(right-left)
  summed <- rowsum(signal,pmin(b,n-1L),reorder=FALSE)
  values <- numeric(n)
  values[as.integer(rownames(summed))+1L] <- summed[,1L]
  stopifnot(all(values>=0),abs(sum(values)-sum(x$score*(end-start)))<1e-10*sum(values))
  values
}

# 26b.2  Use all of the original quiet class for the IgG map ----
# The companion H2AK119ub map applies extra local exclusions. Retaining
# the earlier definition here allows that asymmetric choice to be seen.
summary <- windows <- list()
for (gt in names(tracks)) {
  path <- file.path(folder,tracks[gt])
  for (chr in mouse_autosomes) {
    label <- readRDS(file.path(labels,paste0(chr,".rds")))
    n <- length(label$lab)
    value <- weighted_bins(path,chr,n)
    index <- label$lab*4L+label$ovl
    integral <- rowsum(value,index)
    cell <- numeric(32L)
    cell[as.integer(rownames(integral))+1L] <- integral[,1L]
    hox <- overlap_bins(regions[chrom==chr,.(start=start10,end=end10)],n)
    id <- paste(gt,chr)
    summary[[id]] <- data.table(genotype=gt,chrom=chr,class=rep(class_names,each=4L),
           overlay=rep(overlay_names,8L),integral=cell,hox=sum(value[hox & label$lab<7L]))
    mb <- (seq_len(n)-1L)%/%mb_bins
    quiet <- label$lab %in% c(0L,1L)
    q <- rowsum(value[quiet],mb[quiet])
    v <- numeric(n%/%mb_bins+1L)
    v[as.integer(rownames(q))+1L] <- q[,1L]
    windows[[id]] <- data.table(genotype=gt,chrom=chr,mb=seq_along(v)-1L,integral=v)
    cat(format(Sys.time()),gt,chr,sum(value),"total signal × bp\n")
  }
}
measured <- rbindlist(summary)
sums <- measured[,.(integral=sum(integral)),by=.(genotype,class,overlay)]
sums[,readable_total:=sum(integral[class!="unreadable"]),by=genotype]
sums[,share:=integral/readable_total]
hox <- unique(measured[,.(genotype,chrom,hox)])[,.(hox_signal=sum(hox)),by=genotype]
hox <- merge(hox,unique(sums[,.(genotype,readable_total)]),by="genotype")
hox[,share:=hox_signal/readable_total]
print(hox)
quiet <- rbindlist(windows)
quiet[,share:=integral/hox$readable_total[match(genotype,hox$genotype)]]
write_precise(measured,file.path(out,"by_chromosome.tsv"))
write_precise(sums,file.path(out,"cell_signal.tsv"))
write_precise(hox,file.path(out,"hox_signal.tsv"))
write_precise(quiet,file.path(out,"quiet_windows.tsv.gz"))
cat("Saved IgG signal integrals in",out,"\n")
