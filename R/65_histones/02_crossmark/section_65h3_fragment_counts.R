# 65_histones/02_crossmark/section_65h3_fragment_counts.R
# Does each fragment intersect an active or repressed control peak?
# Unit    One autosomal proper pair in the adult fragment Parquets.
# Inputs  65h regions and masks, 65h2 public histones and 20b ATAC.
# Outputs 65_histones/02_crossmark/tables/fragments/<library>.rds
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65h3_fragment_counts.R

source("shared/formats.R")
folder <- "65_histones/02_crossmark/tables"
out <- file.path(folder,"fragments")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim(file.path(folder,"libraries.tsv"))
peaks <- subset(read.delim(file.path(folder,"regions.tsv.gz")),autosomal)
bins <- read.delim(file.path(folder,"grid_15kb.tsv.gz"))
masks <- readRDS(file.path(folder,"midpoint_masks.rds"))
# For the connected run choose 20b's directory. Otherwise use the
# identical retained pairs. Use HISTONE_ASSAY to repeat a single assay.
atac <- libraries$mark=="ATAC"
pair_dir <- Sys.getenv("BAP1_PAIR_DIR","")
if (nzchar(pair_dir)) libraries$path[atac] <- file.path(pair_dir,basename(libraries$path[atac]))
assay <- Sys.getenv("HISTONE_ASSAY","all")
chosen <- which(libraries$mark==assay | assay=="all")
stopifnot(length(chosen)>0,all(file.exists(libraries$path[chosen])))
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)

# 1. Match mm10 chromosome numbers to the position of their first
# 15 kb bin. The masks use one logical vector per chromosome and class.
chromosomes <- paste0("chr",1:19)
first_bin <- match(chromosomes,bins$chrom)
stopifnot(identical(chromosomes,names(masks)),!anyNA(first_bin))
classes <- names(masks[[1]])
peak_rows <- split(seq_len(nrow(peaks)),factor(peaks$chrom,levels=chromosomes))

# 2. For [s,e), the count is the number of fragments starting before
# e minus those ending at or before s. Keep repeated outer spans.
# A continuous span can cross an interval neither sequenced mate hits.
# Compute each half-open BED count beside the lab's [s-1,e) count.
in_chromosome <- function(left,span,chr_index) {
  rows <- peak_rows[[chr_index]]
  start <- peaks$start[rows]
  end <- peaks$end[rows]
  begins <- sort(left,method="radix")
  ends <- sort(left+span,method="radix")
  before_end <- findInterval(end,begins,left.open=TRUE)
  lab_count <- before_end-findInterval(start-1L,ends)
  bed_count <- before_end-findInterval(start,ends)

  # Up to 99 bp beyond an edge can enter a category by grid rounding.
  # A midpoint in two classes contributes to each, once per class.
  middle <- left+span%/%2L
  cell <- middle%/%100L+1L
  mask <- masks[[chr_index]]
  class_totals <- vapply(mask,function(x) sum(x[cell]),numeric(1))
  bin <- first_bin[chr_index]+middle%/%15000L
  list(rows=rows,lab=lab_count,bed=bed_count,classes=class_totals,bin=bin)
}

# 3. The lower mate MAPQ defines the filter. Split each batch into
# disjoint strata. Their sum is Q0. Their upper stratum alone is Q15.
empty <- list(lab=integer(nrow(peaks)),bed=integer(nrow(peaks)),bins=integer(nrow(bins)),
              classes=setNames(numeric(length(classes)),classes),total=0)
add_group <- function(counts,d) {
  by_chr <- split(seq_len(nrow(d)),d$ch)
  for (chr in names(by_chr)) {
    rows <- by_chr[[chr]]
    x <- in_chromosome(d$left[rows],d$span[rows],as.integer(chr))
    counts$lab[x$rows] <- counts$lab[x$rows]+x$lab
    counts$bed[x$rows] <- counts$bed[x$rows]+x$bed
    counts$classes <- counts$classes+x$classes
    counts$bins <- counts$bins+tabulate(x$bin,nbins=nrow(bins))
  }
  counts$total <- counts$total+nrow(d)
  counts
}
measure <- function(library) {
  file <- pq$ParquetFile(library$path)
  on.exit(file$close())
  q15 <- below <- empty
  for (i in seq_len(as.integer(reticulate::py_to_r(file$num_row_groups)))-1L) {
    batch <- file$read_row_group(i,columns=as.list(c("ch","left","span","mapq")),use_threads=FALSE)
    d <- reticulate::py_to_r(batch$to_pandas(use_threads=FALSE))
    bad <- !d$ch %in% 1:19 | d$span<=0L | d$left<0L | d$mapq<0
    if (anyNA(d) || any(bad)) {print(head(d[bad | !complete.cases(d),])); stop(library$sample)}
    q15 <- add_group(q15,d[d$mapq>=15L,])
    below <- add_group(below,d[d$mapq<15L,])
  }
  q0 <- Map(`+`,q15,below)
  stopifnot(q0$total==library$autosomes,sum(q0$bins)==q0$total,
            sum(q15$bins)==q15$total,all(q0$lab>=q0$bed),!anyNA(q0$classes))
  list(sample=library$sample,accession=library$accession,q0=q0,q15=q15)
}

# 4. Inspect the first library before continuing through the others.
save_library <- function(x) {
  dest <- file.path(out,paste0(x$sample,".rds"))
  saveRDS(x,dest)
  cat(format(Sys.time()),x$q0$total,"pairs,",x$q15$total,"at Q15.",dest,"\n")
}
first <- measure(libraries[chosen[1],])
print(first$q15$classes)
print(head(data.frame(peaks["peak_id"],lab=first$q15$lab,bed=first$q15$bed)))
save_library(first)
for (i in chosen[-1L]) save_library(measure(libraries[i,]))
