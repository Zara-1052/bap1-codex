# 80_discordance/section_80d_count_chromatin.R
# How local is a chromatin change around an active site?
# Unit: an interval in one library, keeping both assay type and genomic band.
# Inputs: 80b intervals, 80c sources, 22a labels, 22g whole peaks and
# retained fragments or the 02b full signal arrays in BAP1_BINS.
# Outputs: 80_discordance/marks/<library>.rds and tables/marks_qc.tsv
# Working directory: research/R
# Rscript 80_discordance/section_80d_count_chromatin.R

source("80_discordance/chromatin_profiles.R")
source("shared/geo_records.R")
source("shared/precision.R")
out <- Sys.getenv("BAP1_DISCORD_MARKS","80_discordance/marks")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
signal_folder <- Sys.getenv("BAP1_BINS",file.path(work,"retained/signal"))
tables <- discord_tables
regions <- region_key()
meta <- read.delim(file.path(tables,"marks.tsv"))
size <- mm10_lengths()
zones <- names(discord_zones)
data.table::setDTthreads(1L)
earlier <- data.table::fread("22_ubiquitin/tables/temporal/peak_counts.tsv.gz",data.table=FALSE)
is_peak <- regions$panel=="element"
stopifnot(identical(regions$id[is_peak],earlier$id))

# 1. Intersect the same set of ten intervals in every sample.
# The full peak and 1 kb center can have different widths and
# centers. A centered 25 kb interval need not be a fixed grid bin.
query <- setNames(lapply(autosomes,function(chr) {
  i <- which(regions$chrom==chr)
  x <- regions[i, ]
  bounds <- do.call(rbind,lapply(zones,function(name) discord_arms(x,name)))
  stopifnot(min(bounds)>=0L,max(bounds)<=size[chr])
  list(i=i,bounds=bounds)
}),autosomes)
print(query$chr1$bounds[1L+(0:9)*length(query$chr1$i), ])
labels <- setNames(lapply(autosomes,function(chr)
          readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab),autosomes)

# 2. Count unique midpoints for one library. 'readable' is the
# autosomal sum outside label 7. Record all midpoints on the fixed
# grid, then apply regional masks later. Multiple peaks may contain
# the same midpoint, even though each fixed bin counts it once.
count_library <- function(row) {
  fragments <- read_parquet(row$file,c("ch","left","span","mapq"))
  stopifnot(!is.unsorted(fragments$ch),min(fragments$ch)==1L,max(fragments$ch)==19L)
  limits <- c(0L,findInterval(1:19,fragments$ch))
  values <- matrix(0L,nrow(regions),length(zones),dimnames=list(NULL,zones))
  grid <- support <- list()
  for (j in 1:19) {
    chr <- autosomes[j]
    k <- (limits[j]+1L):limits[j+1L]
    midpoint <- unique_midpoints(fragments[k, ,drop=FALSE])
    stopifnot(max(midpoint)<size[chr])
    code <- labels[[chr]]
    readable <- code[pmin(midpoint%/%50L+1L,length(code))]<7
    grid[[chr]] <- tabulate(midpoint%/%25000L+1L,nbins=ceiling(size[chr]/25000))
    counts <- count_bands(midpoint,query[[chr]]$bounds)
    values[query[[chr]]$i, ] <- counts
    support[[chr]] <- data.frame(chrom=chr,fragments=length(k),q30=sum(fragments$mapq[k]>=30),
                           unique=length(midpoint),readable=sum(readable))
  }
  totals <- do.call(rbind,support)
  stopifnot(sum(unlist(grid))==sum(totals$unique),min(values)>=0L,
            all(rowSums(values[,1:6])==values[,"region"]))
  if (is.finite(row$readable_total)) {
    stopifnot(sum(totals$readable)==row$readable_total,all(values[is_peak,"full"]==earlier[[row$name]]))
  }
  list(values=values,grid=grid,support=totals)
}

# 3. Mean signal from a binned track uses actual base widths.
# No fragment denominator or count-based log pseudocount applies.
measure_signal <- function(path) {
  values <- matrix(NA_real_,nrow(regions),length(zones),dimnames=list(NULL,zones))
  for (chr in autosomes) {
    signal <- read_h5(path,chr)
    stopifnot(length(signal)==ceiling(size[chr]/50))
    values[query[[chr]]$i, ] <- track_bands(signal,query[[chr]]$bounds)
  }
  stopifnot(all(is.finite(values)))
  list(values=values,grid=NULL,support=NULL)
}

# 4. Save each preparation separately so changing one source does
# not require rerunning all other libraries. Mark the source digest
# separately from the digest of the R result.
profile_library <- function(i) {
  row <- meta[i, ]
  path <- if (row$kind=="count") row$file else file.path(signal_folder,paste0(row$name,".h5"))
  hash <- file_sha(path)
  if (!is.na(row$expected) && row$expected!=hash) stop("Unexpected fragment digest for ",row$name)
  x <- if (row$kind=="count") count_library(row) else measure_signal(path)
  if (i==1L) {
    print(x$support)
    print(x$values[1:3, ])
  }
  result <- file.path(out,paste0(row$name,".rds"))
  saveRDS(x,result)
  cat(row$name,row$kind,nrow(x$values),"profiles,",sum(x$support$readable),"readable fragments\n")
  data.frame(name=row$name,sha256=file_sha(result),source_sha256=hash,
             readable=sum(x$support$readable),unique=sum(x$support$unique),n=nrow(x$values))
}
# The optional list is a comma-separated subset of library names.
# Give a partial replay a distinct output directory.
focus <- Sys.getenv("BAP1_DISCORD_LIBRARIES")
ids <- if (nzchar(focus)) match(strsplit(focus,",",fixed=TRUE)[[1]],meta$name) else seq_len(nrow(meta))
stopifnot(!anyNA(ids),!anyDuplicated(ids))
parts <- parallel::mclapply(ids,profile_library,mc.cores=workers,mc.preschedule=FALSE)
errors <- which(!vapply(parts,is.data.frame,TRUE))
if (length(errors)) stop(meta$name[ids[errors[1]]]," ",parts[[errors[1]]])
qc <- do.call(rbind,parts)
path <- if (nzchar(focus)) file.path(out,"marks_qc.tsv") else file.path(tables,"marks_qc.tsv")
write_precise(qc,path)
cat(nrow(qc),"library summaries in",path,"\n")
