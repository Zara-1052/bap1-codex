# 64_atac/section_64d_outer_fragments.R
# What counts if the entire fragment between paired ends can supply a peak?
# Unit    A proper-pair fragment on an autosome, retained separately at MAPQ 0 and 15.
# Inputs  64a paired Parquets, two 64b universes and mm10 chromosome lengths.
# Outputs 64_atac/tables/counts_{fullpeak,summit,bins10k,bed_full}_q{0,15}.tsv.gz,
#         bins10k.tsv.gz, library_stats.tsv and fragment_lengths.tsv.gz.
# From research/R in mariner_env run   Rscript 64_atac/section_64d_outer_fragments.R

source("shared/precision.R")
source("shared/formats.R")
folder <- "64_atac/tables"
out <- Sys.getenv("ATAC_OUTER_OUTPUT",folder)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"libraries.tsv"))
# Set BAP1_PAIR_DIR to the output of 20b for a rebuild from BAMs.
# Leave it unset to start at the retained Parquets.
pairs <- Sys.getenv("BAP1_PAIR_DIR","")
if (nzchar(pairs)) samples$fragments <- file.path(pairs,basename(samples$fragments))
stopifnot(all(file.exists(samples$fragments)))
print(samples[c("library","fragments")])
full <- read.delim(file.path(folder,"universe_fullpeak_autosomal.tsv.gz"))
summit <- read.delim(file.path(folder,"universe_summit_autosomal.tsv.gz"))
sizes <- read.table(Sys.getenv("ATAC_SIZES","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes"),
                    col.names=c("chr","length"))
chromosomes <- paste0("chr",1:19)
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)

# 1. A 10 kb reference grid ends exactly at the assembly boundary.
# Use one-based closed coordinates here, as in both published tables.
bins <- do.call(rbind,lapply(chromosomes,function(chr) {
  n <- sizes$length[match(chr,sizes$chr)]
  left <- seq(0,n-1L,by=10000L)
  data.frame(chr,start=left+1L,end=pmin(left+10000L,n))
}))
bins$rid <- seq_len(nrow(bins))-1L
write_precise(bins,file.path(out,"bins10k.tsv.gz"))

# 2. The historical overlap interprets each lab start as one-based.
# The full-peak consensus was constructed from a BED with its start
# copied unchanged. In bed_full honor the original zero-based start.
# A sequenced read can fall outside a region that its fragment crosses.
intervals <- function(x,bed=FALSE) {
  chromosome <- match(x$chr,chromosomes)
  first <- x$start-as.integer(!bed)
  stopifnot(!anyNA(chromosome),all(first<x$end),all(x$end<2^28))
  data.frame(rid=x$rid,left=chromosome*2^28+first,right=chromosome*2^28+x$end)
}
regions <- list(fullpeak=intervals(full),summit=intervals(summit),bins10k=intervals(bins),
                bed_full=intervals(full,TRUE))
print(vapply(regions,nrow,integer(1)))
# For [s,e), the number of overlapping fragments is the number that
# start before e minus the number that end at or before s.
overlap_counts <- function(region,starts,ends) {
  findInterval(region$right,starts,left.open=TRUE)-findInterval(region$left,ends)
}
midpoint <- function(histogram) {
  n <- sum(histogram)
  positions <- floor(c((n+1)/2,(n+2)/2))
  mean(findInterval(positions-1,cumsum(histogram)))
}

# 3. Stream raw Parquet row groups. There is no duplicate collapse,
# so independent batches can be added exactly, including repeated
# coordinates on the boundary. Use the lower MAPQ of the two mates.
measure <- function(path,library) {
  reader <- pq$ParquetFile(path)
  on.exit(reader$close())
  empty <- lapply(regions,function(x) integer(nrow(x)))
  result <- list(q0=empty,q15=empty)
  histogram <- integer(65536L)
  q15 <- q30 <- 0
  for (i in seq_len(as.integer(reticulate::py_to_r(reader$num_row_groups)))-1L) {
    group <- reader$read_row_group(i,columns=as.list(c("ch","left","span","mapq")),use_threads=FALSE)
    d <- reticulate::py_to_r(group$to_pandas(use_threads=FALSE))
    if (any(!d$ch %in% 1:19 | d$span<=0 | d$left<0)) stop("Ineligible fragment in ",library," row group ",i)
    q15 <- q15+sum(d$mapq>=15L)
    q30 <- q30+sum(d$mapq>=30L)
    histogram <- histogram+tabulate(d$span+1L,nbins=length(histogram))
    left <- d$ch*2^28+d$left
    right <- left+d$span
    for (minimum in c(0L,15L)) {
      key <- paste0("q",minimum)
      use <- d$mapq>=minimum
      starts <- sort(left[use],method="radix")
      ends <- sort(right[use],method="radix")
      for (name in names(regions)) {
        n <- overlap_counts(regions[[name]],starts,ends)
        result[[key]][[name]] <- result[[key]][[name]]+n
      }
    }
  }
  stats <- data.frame(library,proper_autosomal=sum(histogram),q15,q30,
    span_lt120=sum(histogram[1:120]),span_120_250=sum(histogram[121:250]),
    span_ge250=sum(histogram[251:65536]),span_median=midpoint(histogram),
    span_hist_30_60=paste0("[",paste(histogram[31:61],collapse=", "),"]"),
    q15_in_fullpeak=sum(result$q15$fullpeak),q15_in_summit=sum(result$q15$summit))
  cat(library,stats$proper_autosomal,"proper autosomal pairs,",stats$q15,"at Q15\n")
  list(counts=result,histogram=histogram,stats=stats)
}

# 4. Keep the original order of the twelve samples and the row IDs
# across all coordinate and quality alternatives.
counts <- lapply(seq_len(nrow(samples)),function(i) measure(samples$fragments[i],samples$library[i]))
stats <- do.call(rbind,lapply(counts,"[[","stats"))
write_precise(stats,file.path(out,"library_stats.tsv"))
sizes <- do.call(cbind,lapply(counts,"[[","histogram"))
colnames(sizes) <- samples$library
nonzero <- rowSums(sizes)>0
write_precise(data.frame(span=which(nonzero)-1L,sizes[nonzero,]),file.path(out,"fragment_lengths.tsv.gz"))
for (quality in c("q0","q15")) {
  for (name in names(regions)) {
    value <- do.call(cbind,lapply(counts,function(x) x$counts[[quality]][[name]]))
    colnames(value) <- samples$library
    file <- file.path(out,paste0("counts_",name,"_",quality,".tsv.gz"))
    write_precise(data.frame(rid=regions[[name]]$rid,value),file)
    cat("Saved",nrow(value),"regions to",file,"\n")
  }
}
