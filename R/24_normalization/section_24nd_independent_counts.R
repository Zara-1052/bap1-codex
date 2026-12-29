# 24_normalization/section_24nd_independent_counts.R
# Do alternate peak and background rules recover the same counts?
# Unit is an autosomal endpoint pair or one genomic bin.
# Inputs are the 24na sample and peak catalog, 22a and 27o labels,
# original adult fragments and the archived ESC Parquets.
# Outputs are tables/independent/counts/<run>.rds and compact check tables.
# Working directory is research/R
# Rscript 24_normalization/section_24nd_independent_counts.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/endpoint_counts.R")
root <- peak_result_dir("24_normalization","tables")
folder <- file.path(root,"independent/counts")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
libraries <- fread(file.path(root,"libraries.tsv"),na.strings="NA")
hox <- fread(file.path(root,"hox.tsv"))
peaks <- readRDS(file.path(root,"peaks.rds"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
esc <- file.path(work,"retained/polycomb/conway/full/aligned")
subset_runs <- Sys.getenv("BAP1_NORM_RUNS")
if (nzchar(subset_runs)) {
  ids <- strsplit(subset_runs,",",fixed=TRUE)[[1L]]
  stopifnot(all(ids %in% libraries$run))
  libraries <- libraries[run %in% ids]
}

# 24nd.1  Sort adult fragments by an independent numeric key ----
# The original checker packed a chromosome, left end and insert length.
# All such integers on chr1–19 fall below 2^53 and are exact as doubles.
read_pairs <- function(sample) {
  if (sample$system=="adult") {
    raw <- as.data.table(read_parquet(sample$path,c("ch","left","span","mapq")))
    n <- nrow(raw)
    d <- raw[ch %in% 1:19 & mapq>=30L]
    stopifnot(all(d$span>=1L & d$span<2^16),all(d$left<2^32))
    key <- d$ch*2^48+d$left*2^16+d$span
    stopifnot(max(key)<2^53)
    unique_keys <- unique(sort(key,method="radix"))
    f <- data.table(ch=as.integer(unique_keys%/%2^48),left=as.integer((unique_keys%%2^48)%/%2^16),
                    span=as.integer(unique_keys%%2^16))
    f[,mid:=left+span%/%2L]
  } else {
    raw <- as.data.table(read_parquet(file.path(esc,paste0(sample$run,".parquet")),c("ch","left","span")))
    n <- nrow(raw)
    f <- raw[ch %in% 1:19,.(ch,left,span,mid=left+(span-1L)%/%2L)]
  }
  list(n=n,fragments=f)
}

# 24nd.2  Count only readable midpoints for the first verification ----
# The far-mask reference now includes all adult control peak intervals
# from the BEDs, including masked portions of peaks. The direct verifier
# also required a readable midpoint within the consensus peak itself.
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  system <- sample$system
  records <- read_pairs(sample)
  f <- records$fragments
  panel <- peaks[[paste(system,sample$mark,sep="_")]]
  report <- list()
  rows <- split(seq_len(nrow(f)),factor(f$ch,levels=1:19))
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    zones <- readRDS(file.path(root,"masks",paste0(system,"_",chr,".rds")))
    points <- f$mid[rows[[j]]]
    pos <- pmin(points%/%50L+1L,length(zones$class))
    keep <- zones$readable[pos]
    b <- pos[keep]
    m <- sort(points[keep],method="radix")
    counts <- tabulate(as.integer(zones$class[b])+1L,8L)
    overlay <- if (system=="adult") tabulate(as.integer(zones$overlay[b])+1L,4L) else integer(4L)
    selected <- hox[ch==j]
    n_hox <- sum(site_bounds(m,selected$start,selected$end)$n)
    at <- panel[chrom==chr]
    # Recount twice on the same regions. This isolates the effect of
    # applying the whole-genome readability rule to peak-level TMM.
    readable <- site_bounds(m,at$start,at$end)$n
    all_mid <- site_bounds(sort(points,method="radix"),at$start,at$end)$n
    fixed <- lapply(c(20L,200L,2000L),function(k)
              tabulate((b-1L)%/%k+1L,ceiling(length(zones$class)/k)))
    positive <- NULL
    if (system=="adult" && sample$mark=="H2AK119ub") {
      x <- f[rows[[j]]]
      coverage <- span_coverage(x,length(zones$readable))
      positive <- list(occupied=pack_selection(coverage>0L),
           hist=tabulate(coverage[!zones$masks$historical],nbins=max(coverage)))
    }
    report[[chr]] <- list(stats=c(N=length(b),hox=n_hox,far=sum(zones$far_check[b]),
                       setNames(counts,class_names),setNames(overlay,paste0("ov_",overlay_names))),
          kb=fixed[[1L]],kb10=fixed[[2L]],kb100=fixed[[3L]],readable=readable,all_mid=all_mid,coverage=positive)
  }
  stats <- Reduce(`+`,lapply(report,"[[","stats"))
  cat(sample$name,system,sample$mark,records$n,nrow(f),stats[["N"]],stats[["far"]],stats[["hox"]],"\n")
  saveRDS(list(library=sample,n_loaded=records$n,n_kept=nrow(f),stats=stats,counts=report),
          file.path(folder,paste0(sample$run,".rds")))
  gc()
}
cat("Saved independently filtered counts in",folder,"\n")

