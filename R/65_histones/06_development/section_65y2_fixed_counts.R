# 65_histones/06_development/section_65y2_fixed_counts.R
# How many high-quality adult fragments occupy each developmental region?
# Unit    A unique autosomal endpoint pair at one developmental peak or summit.
# Inputs  65y sites, 59e mapping records, eighteen retained fragment tables.
# Outputs 65_histones/06_development/tables/counts/<sample>.rds.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65y2_fixed_counts.R

source("shared/formats.R")
source("20_fragments/fragment_windows.R")
folder <- "65_histones/06_development/tables"
out <- file.path(folder,"counts")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim(file.path(folder,"libraries.tsv"))
sites <- read.delim(file.path(folder,"sites.tsv.gz"))
chromosomes <- paste0("chr",1:19)
# Restrict to particular sample names (comma-separated) to repeat one
# measurement. Without a setting all 18 alignments are recalculated.
samples <- Sys.getenv("HISTONE_LIBRARY","")
if (nzchar(samples)) libraries <- libraries[libraries$sample %in% strsplit(samples,",")[[1]],]
stopifnot(nrow(libraries)>0L)
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)

# 1. Order matters. Filter the lower mate MAPQ before removing
# repeated endpoints. The first retained copy in the source and
# the last in 20b have the same genomic position and length.
within_chromosome <- function(f,regions) {
  passed <- which(f$mapq>=30L)
  first <- passed[!duplicated(f$left[passed]*65536+f$span[passed])]
  last <- which(midpoint_filters(f)$unique)
  stopifnot(all(f$span>0L & f$span<=65535L),
            identical(f$left[first],f$left[last]),identical(f$span[first],f$span[last]))
  middle2 <- 2*f$left[first]+f$span[first]-1
  middle <- sort(floor(middle2/2),method="radix")
  counts <- midpoint_count(middle,regions$start,regions$end-1L)
  # Keep the original extremes and maximum-count row as direct
  # two-times-midpoint checks, independent of the sorted count.
  probes <- c(which.max(counts),1L,nrow(regions))
  exact <- vapply(probes,function(i) sum(middle2>=2*regions$start[i] & middle2<2*regions$end[i]),integer(1))
  stopifnot(all(exact==counts[probes]))
  checks <- data.frame(regions[probes,c("region","dev_id","chrom","start","end")],exact)
  list(counts=counts,depth=length(first),checks=checks)
}

# 2. Use a single chromosome pass over the complete source so that
# a duplicate spanning two Parquet groups still counts once.
measure <- function(sample) {
  if (digest::digest(sample$path,file=TRUE,algo="sha256")!=sample$source) stop("Changed ",sample$sample)
  f <- read_parquet(sample$path,c("ch","left","span","mapq"))
  stopifnot(nrow(f)==sample$autosomes,!is.unsorted(f$ch),sum(f$mapq>=30L)==sample$q30)
  cut <- c(0L,findInterval(seq_along(chromosomes),f$ch))
  positions <- integer(nrow(sites))
  depth <- numeric(length(chromosomes))
  probes <- list()
  for (i in seq_along(chromosomes)) {
    rows <- seq.int(cut[i]+1L,cut[i+1L])
    index <- sites$chrom==chromosomes[i]
    stopifnot(all(f$ch[rows]==i),any(index))
    one <- within_chromosome(f[rows,],sites[index,])
    positions[index] <- one$counts
    depth[i] <- one$depth
    probes[[i]] <- one$checks
  }
  stopifnot(sum(depth)==sample$unique,min(positions)>=0L)
  list(sample=sample$sample,positions=positions,depth=depth,probes=do.call(rbind,probes))
}
for (i in seq_len(nrow(libraries))) {
  result <- measure(libraries[i,])
  file <- file.path(out,paste0(result$sample,".rds"))
  saveRDS(result,file)
  cat(format(Sys.time()),sum(result$depth),"unique pairs,",sum(result$positions),"assignments in",file,"\n")
}
