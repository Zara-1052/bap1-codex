# 26_background/section_26a_megabases.R
# How much usable quiet territory and signal does each megabase contain?
# Unit: one zero-based 1 Mb window × one adult public library.
# Inputs: 22a control classes, 22d library key, paired fragments and the
# two distinct sets of exclusions used by the regional comparisons.
# Outputs: tables/windows/ per-library counts and territory in each mask.
# Working directory: research/R
# Rscript 26_background/section_26a_megabases.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
out <- "26_background/tables/windows"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
labels <- "22_ubiquitin/tables/labels"
mb_bins <- 1000000L%/%50L
blacklists <- c(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
                "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")
excluded <- rbindlist(lapply(blacklists,read_bed))
cre <- data.table(chrom=c("chr6","chr8","chr8"),start=c(64725000L,49660000L,30000000L),
                  end=c(64735000L,49835000L,43000000L))
metadata <- fread("22_ubiquitin/tables/library_key.tsv")[input=="public"]
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if(nzchar(focus)) metadata <- metadata[library %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(metadata)>0L)
print(metadata[, .N,by=.(mark,genotype)])

# 26a.1  Keep the two historical exclusions separate ----
# In the four-mark map, remove blacklisted bins from quiet only. Keep
# every readable midpoint in the library denominator. For the separate
# genic and intergenic maps, remove three Cre intervals from both. The
# latter includes one extra 50 bp end bin. Preserve the half-open variant.
masks <- geometry <- list()
for (chr in mouse_autosomes) {
  label <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  n <- length(label)
  all <- seq_len(n)
  keep <- !overlap_bins(excluded[chrom==chr],n)
  historical <- !overlap_bins(cre[chrom==chr,.(start,end=end+1L)],n)
  half_open <- !overlap_bins(cre[chrom==chr],n)
  code <- label + 8L*keep + 16L*historical + 32L*half_open
  masks[[chr]] <- as.raw(code)
  m <- n%/%mb_bins+1L
  mb <- (all-1L)%/%mb_bins+1L
  tally <- function(ok) tabulate(mb[ok],m)
  geometry[[chr]] <- data.table(chrom=chr,mb=seq_len(m)-1L,bins=tabulate(mb,m),
      quiet_bp=50L*tally(label<2L & keep),readable=tally(label<7L),
      cre_readable=tally(label<7L & historical),cre_inter=tally(label==0L & historical),
      cre_genic=tally(label==1L & historical),
      bed_readable=tally(label<7L & half_open),bed_inter=tally(label==0L & half_open),
      bed_genic=tally(label==1L & half_open))
}
areas <- rbindlist(geometry)
print(areas[,.(windows=.N,partial=sum(bins<mb_bins),readable=sum(readable),
               recovered_end_bins=sum(bed_readable-cre_readable))])
if (!nzchar(focus) || Sys.getenv("BAP1_WINDOW_GEOMETRY")=="yes") fwrite(areas,file.path(out,"territory.tsv"),sep="\t")

# 26a.2  Count high-quality unique midpoints by the same window rule ----
# The right central base of an even span is assigned to a 50 bp bin.
# Keep empty windows as zeros and identify the final partial window.
for (i in seq_len(nrow(metadata))) {
  sample <- metadata[i]
  f <- library_fragments(sample,work,pair_dir="")
  rows <- split(seq_len(nrow(f)),f$ch)
  measured <- list()
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    d <- f[rows[[as.character(j)]]]
    use <- quality_filters(d)$q30_dedup
    b <- (d$left[use]+d$span[use]%/%2L)%/%50L
    code <- as.integer(masks[[chr]][b+1L])
    stopifnot(!anyNA(code))
    label <- code%%8L
    keep <- bitwAnd(code,8L)>0L
    historical <- bitwAnd(code,16L)>0L
    half_open <- bitwAnd(code,32L)>0L
    mb <- b%/%mb_bins+1L
    m <- nrow(geometry[[chr]])
    tally <- function(ok) tabulate(mb[ok],m)
    measured[[chr]] <- data.table(chrom=chr,mb=seq_len(m)-1L,n=tally(label<2L & keep),
       readable=tally(label<7L),cre_readable=tally(label<7L & historical),
       cre_inter=tally(label==0L & historical),cre_genic=tally(label==1L & historical),
       bed_readable=tally(label<7L & half_open),bed_inter=tally(label==0L & half_open),
       bed_genic=tally(label==1L & half_open))
  }
  results <- rbindlist(measured)
  results[,srr:=sample$srr]
  stopifnot(identical(results$chrom,areas$chrom),identical(results$mb,areas$mb),
            all(results$n<=results$readable))
  cat(format(Sys.time()),sample$name,sum(results$n),"quiet of",sum(results$readable),"readable midpoints\n")
  saveRDS(results,file.path(out,paste0(sample$srr,".rds")))
  rm(f,rows)
  gc()
}
cat("Saved megabase profiles in",out,"\n")
