# 29_shipman/section_29sh03_deposited_profiles.R
# Are the same 10 kb windows measurable in each of the 30 cell-line libraries?
# Unit    one retained CPM signal per complete genomic window and deposited library
# Inputs  29sh01 samples, 29sh02 sequence grid, deposited NPZ tiles, file receipts and optional original BigWigs
# Outputs complete profile matrix, common valid windows, track summaries, five probes per chromosome
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh03_deposited_profiles.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
source("29_shipman/deposited_signal.R")
panel <- fread(file.path(out,"shipman_sources.tsv"))
grid <- readRDS(file.path(out,"grid.rds"))
width <- 10000L
locations <- Sys.getenv("BAP1_SHIPMAN_BW",file.path(archive,"bigwig"))
np <- reticulate::import("numpy",convert=FALSE)
condition_order <- c("QuiKO","QKO","Parental")
assay_order <- c("H3K36me3","H3K27me3","H3K36me2","H3K9me3")
work <- panel[order(match(condition,condition_order),match(mark,assay_order),rep)]

# 29sh03.1  Follow one published track back to its earliest local measurement ----
# The retained products hold one float32 mean per complete 10 kb
# window. If the original named BigWig is available, integrate its
# intervals directly. Keep that comparison distinct from a probe of
# the summary array. Never substitute a different profile.
first <- work[1L]
sample_file <- file.path(archive,paste0(first$gsm,".npz"))
first_values <- read_npz(sample_file,"chr1")[[1L]]
print(cbind(grid[chrom=="chr1"][1:5,.(chrom,start,end,masked)],cpm=first_values[1:5]))
cat("First deposited profile",first$gsm,first$title,"\n")

# 29sh03.2  Preserve one-to-one sample, checksum and chromosome keys ----
# Select complete bins in fixed autosome order and preserve missing
# measurements until the intersection is defined. The source program
# discarded the original BigWig after the 10 kb means were written.
profiles <- checks <- samples <- list()
for (i in seq_len(nrow(work))) {
  entry <- work[i]
  id <- entry$gsm
  path <- file.path(archive,paste0(id,".npz"))
  metadata <- jsonlite::fromJSON(file.path(archive,paste0(id,".json")))
  digest <- fingerprint(path)
  if (metadata$gsm!=id || metadata$url!=entry$url || digest!=metadata$saved_sha) stop("Track identity ",id)
  bw <- file.path(locations,basename(entry$url))
  if (!file.exists(bw)) bw <- file.path(locations,paste0(id,".bw"))
  available <- file.exists(bw)
  if (available && (file.size(bw)!=metadata$bytes || fingerprint(bw)!=metadata$sha256))
    stop("Wrong BigWig release for ",id)
  stored <- read_npz(path)
  stopifnot(identical(names(stored),autos))
  values <- list()
  rng <- np$random$default_rng(147288L)
  for (chr in autos) {
    y <- if (available) read_chromosome(bw,chr,bp[[chr]]) else stored[[chr]]
    if (length(y)!=bp[[chr]]%/%width || any(y<0,na.rm=TRUE)) stop(id," invalid bins on ",chr)
    values[[chr]] <- y
    bins0 <- probe_locations(y,rng)
    check <- data.table(gsm=id,chrom=chr,start=bins0*width,end=(bins0+1L)*width,
            retained=stored[[chr]][bins0+1L],estimated=y[bins0+1L],source_present=available)
    if (available) {
      handle <- reticulate::import("pyBigWig",convert=TRUE)$open(bw)
      check[,direct:=vapply(seq_len(.N),function(j)
        handle$stats(chr,start[j],end[j],type="mean",exact=TRUE)[[1L]],0)]
      handle$close()
    } else check[,direct:=NA_real_]
    checks[[paste(id,chr)]] <- check
  }
  pooled <- unlist(values,use.names=FALSE)
  profiles[[id]] <- pooled
  samples[[id]] <- data.table(gsm=id,url=entry$url,bytes=metadata$bytes,sha256=metadata$sha256,
       n=length(pooled),tested=sum(is.finite(pooled)),median=float32(median(pooled,na.rm=TRUE)),
       q99=upper_percentile(pooled),saved_sha=digest,source_present=available,
       double_q99=quantile(pooled,.99,na.rm=TRUE,names=FALSE))
}
files <- rbindlist(samples)
print(files[,.(files=.N,median_min=min(median),median_max=max(median)),by=source_present])
write_precise(files,file.path(out,"tracks.tsv"))
write_precise(rbindlist(checks),file.path(out,"probes.tsv.gz"))

# 29sh03.3  Require common coverage before splitting by genomic context ----
# A library with an encoded zero in the whole bin counts as measured.
# Keep all rows, including any that fail, for review.
profile <- do.call(cbind,profiles[panel$gsm])
stopifnot(nrow(profile)==nrow(grid),identical(colnames(profile),panel$gsm))
grid[,n_measured:=rowSums(is.finite(profile))]
grid[,valid:=!masked & n_measured==ncol(profile)]
print(grid[,.(bins=.N,far=sum(intergenic_far),outside_islands=sum(intergenic_far & !island)),by=.(valid,n_measured)])
saveRDS(list(grid=grid,cpm=profile,samples=panel),file.path(out,"deposited.rds"))
write_precise(grid[,.(row0,chrom,start,end,n_measured,masked,valid)],file.path(out,"support.tsv.gz"))
cat("Saved common coverage and the complete deposited measurements in",out,"\n")
