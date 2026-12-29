# 65_histones/01_runs/section_65f_window_counts.R
# What would the abandoned P12 H3K27me3 BAM-based grouping check have measured?
# Unit    A primary first mate from a proper pair overlapping one August summit window.
# Inputs  20a public-run map, the sorted P12 BAMs, 65c count windows and 20b htslib decoder.
# Outputs 65_histones/01_runs/partitions/{samples.tsv,windows.bed,first_end.tsv.gz,
#         all_mates.tsv.gz,selection.tsv}. This is a recovered exploratory test.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65f_window_counts.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("20_fragments/mate_table.R")
source("65_histones/01_runs/report_reader.R")
root <- "65_histones/01_runs"
out <- file.path(root,"partitions")
dir.create(out,showWarnings=FALSE)
windows <- readRDS(file.path(root,"tables/reports.rds"))$p12_me3_08052025_CT$data
registry <- read.delim("20_fragments/tables/local_bams.tsv")
mariner <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env")
decoder <- compile_bam_reader(mariner)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("HISTONE_WORKERS","1"))

# 1. Establish the actual public BAM per library. The source named
# the eight public BAMs but its order file is missing. Fix alternating
# controls and mutants as in the later normalized count matrix.
samples <- subset(registry,stage=="P12" & assay=="H3K27me3" & role=="primary")
samples$id <- tolower(sub("^H3K27me3Early","",samples$sample))
ids <- paste0(rep(c("ctrl","mut"),4),rep(1:4,each=2L))
stopifnot(setequal(ids,samples$id),nrow(samples)==8L)
samples <- samples[match(ids,samples$id),]
stopifnot(all(file.exists(samples$bam)),all(sub("[0-9]+$","",samples$id)==samples$gt))
write_precise(samples,file.path(out,"samples.tsv"))

# 2. Summit windows in this report are one-based closed. Preserve
# file order in the count matrix while querying disjoint ranges in
# coordinate order. A read overlapping several windows counts in each.
targets <- data.frame(chrom=windows$chr,s0=windows$start-1L,end=windows$end)
data.table::fwrite(targets,file.path(out,"windows.bed"),sep="\t",col.names=FALSE)
chromosomes <- sort(unique(targets$chrom),method="radix")
offset <- match(targets$chrom,chromosomes)*2^28
index <- order(offset+targets$s0)
left <- (offset+targets$s0)[index]
right <- (offset+targets$end)[index]
stopifnot(all(right>left),all(head(right,-1L)<=tail(left,-1L)),all(targets$s0>=0))
count_windows <- function(x,select,code) {
  start <- code[select]+x[select,"pos"]
  end <- code[select]+x[select,"end"]
  lo <- findInterval(start,right)
  hi <- findInterval(end,left.open=TRUE,vec=left)
  n <- hi-lo
  keys <- rep(lo,n)+sequence(n)
  tabulate(index[keys],nbins=nrow(targets))
}

# 3. The original multicov sampled both mates. The subsequent
# pysam attempt kept read one, proper pairs and MAPQ >=15. Stream
# the BAM once, saving both distinct measurements. The decoder
# returns each CIGAR-aware reference end without applying a filter.
measure <- function(i) {
  path <- samples$bam[i]
  dictionary <- names(scanBamHeader(path)[[1L]]$targets)
  code <- match(dictionary,chromosomes)*2^28
  stream <- pipe(paste(shQuote(decoder),shQuote(path)),open="rb")
  on.exit(close(stream))
  one <- both <- integer(nrow(windows))
  totals <- c(records=0,mapq=0,first=0,all=0)
  repeat {
    block <- readBin(stream,integer(),n=300000L*9L,size=4L)
    complete <- length(block)%%9L==1L && tail(block,1L)==-2147483647L
    if (complete) block <- head(block,-1L)
    if (length(block)%%9L!=0L || (!complete && length(block)==0L)) stop("Truncated BAM ",path)
    x <- matrix(block,ncol=9L,byrow=TRUE,dimnames=list(NULL,
         c("tid","mtid","pos","mpos","end","flag","q","tlen","same")))
    if (!nrow(x)) break
    base <- code[pmax(1L,x[,"tid"]+1L)]
    flag <- function(mask) bitwAnd(x[,"flag"],mask)!=0L
    use <- x[,"q"]>=15L & !is.na(base) & !flag(4L)
    first <- use & flag(2L) & flag(64L) & !flag(256L+2048L)
    all <- use & !flag(512L+1024L)
    totals <- totals+c(nrow(x),sum(use),sum(first),sum(all))
    one <- one+count_windows(x,first,base)
    both <- both+count_windows(x,all,base)
    if (complete) break
  }
  cat(samples$id[i],sum(one),"read-one assignments,",sum(both),"all-mate assignments\n")
  list(first=one,all=both,selection=data.frame(sample=samples$id[i],as.list(totals)))
}
data <- parallel::mclapply(seq_len(nrow(samples)),measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(data,is.list,TRUE))
if (length(bad)) stop("Count failure for ",ids[bad[1]])
first <- do.call(cbind,lapply(data,"[[","first"))
both <- do.call(cbind,lapply(data,"[[","all"))
colnames(first) <- colnames(both) <- ids
write_precise(data.frame(targets,first),file.path(out,"first_end.tsv.gz"))
write_precise(data.frame(targets,both),file.path(out,"all_mates.tsv.gz"))
write_precise(do.call(rbind,lapply(data,"[[","selection")),file.path(out,"selection.tsv"))
cat("Saved two counts for all",nrow(targets),"windows in",out,"\n")
