# 24_scale/section_24e1_track_inputs.R
# Which normalization pass made the displayed H2AK119ub tracks?
# Unit: one adult track and a 50 bp bin on chromosome 19.
# Inputs: 02a track key, 22d public labels, normalization and display BigWigs.
# Outputs: tables/trace/version_hashes.tsv and chr19_ratios.tsv.
# Working directory: research/R
# Rscript 24_scale/section_24e1_track_inputs.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
out <- "24_scale/tables/trace"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
lab <- "/media/rs_256/normalization"
chromosome <- "chr19"
plot_tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[
  stage=="adult" & role=="primary" & mark=="ub"]
public <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
  stage=="adult" & mark=="ub",.(lib=sub("H2AK119ubLate","",library),genotype,date,srr)]

# 24e1.1  Separate the rounded plotted version from its input and other copies ----
# Verify every byte via file digests. A truncated Ctrl5-ab copy has a
# different size and a second file omitting its hyphen. Both remain visible.
plot_tracks[,lib:=sub(".bw$","",sub("H2AK119ub","",basename(path)))]
catalog <- merge(public,plot_tracks[,.(lib,track,plotted=path)],by="lib",all=TRUE)
stopifnot(nrow(catalog)==12L,!anyNA(catalog),!anyDuplicated(catalog$lib))
catalog[,input:=file.path(lab,basename(plotted))]
catalog[,rnorm:=sub(".bw$","_rnorm.bw",input)]
catalog[,ab:=sub(".bw$","-ab.bw",plotted)]
catalog[,alternate_ab:=sub(".bw$","ab.bw",plotted)]
catalog[,dec:=sub(".bw$","-badagreementwithpriordata.bw",plotted)]
versions <- c("plotted","rnorm","input","ab","alternate_ab","dec")
for (k in versions) {
  paths <- catalog[[k]]
  present <- file.exists(paths)
  if (k %in% versions[1:4] && !all(present)) stop("Missing ",paths[!present][1L])
  hashes <- rep(NA_character_,length(paths))
  hashes[present] <- unname(tools::md5sum(paths[present]))
  catalog[,(paste0(k,"_hash")):=hashes]
  catalog[,(paste0(k,"_size")):=file.size(paths)]
  cat(k,sum(present),"tracks\n")
}
stopifnot(all(catalog$plotted_hash==catalog$rnorm_hash))
print(catalog[,.(lib,same_as_input=input_hash==plotted_hash,ab_intact=ab_hash==plotted_hash,
                 alternate_intact=alternate_ab_hash==plotted_hash)])
fwrite(catalog,file.path(out,"version_hashes.tsv"),sep="\t",na="NA")

# 24e1.2  Read the last scaling factor directly from the two files ----
# Retain gaps as missing so absence of a record cannot masquerade as
# recorded zero signal. A stricter minimum limits rounding error in y/x.
expand_runs <- function(path) {
  x <- read_bigwig(path,chromosome)
  n <- ceiling(attr(x,"chrom_length")/50L)
  first <- x$start%/%50L
  size <- (x$end-1L)%/%50L + 1L-first
  pos <- rep(first,size)+sequence(size)
  signal <- rep(NA_real_,n)
  signal[pos] <- rep(x$value,size)
  signal
}
ratios <- rbindlist(lapply(seq_len(nrow(catalog)),function(i) {
  x <- expand_runs(catalog$input[i])
  y <- expand_runs(catalog$rnorm[i])
  ok <- is.finite(x) & is.finite(y)
  keep <- ok & x>.5
  high <- ok & x>3
  ratio <- y[high]/x[high]
  limits <- quantile(ratio,c(.05,.25,.75,.95))
  data.table(lib=catalog$lib[i],n=sum(keep),n_gt3=sum(high),missing=sum(!ok),
    median_ratio=median(y[keep]/x[keep]),median_gt3=median(ratio),
    q05=limits[1],q25=limits[2],q75=limits[3],q95=limits[4],corr=cor(x[keep],y[keep]),
    zero_mismatch=sum((x==0)!=(y==0),na.rm=TRUE))
}))
print(ratios[,.(lib,n,median_ratio,median_gt3,corr,zero_mismatch)])
write_precise(ratios,file.path(out,"chr19_ratios.tsv"))
cat("Saved identities and empirical scaling factors in",out,"\n")
