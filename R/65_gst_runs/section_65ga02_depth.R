# 65_gst_runs/section_65ga02_depth.R
# What does each candidate library-size denominator actually count?
# Unit    One aligned end or one positive-length autosomal fragment.
# Inputs  65ga01 GST library key, full BAMs and 66n1 fragment files.
# Outputs 65_gst_runs/tables/ library_size.tsv, depth_by_chr.tsv and bam_flags.tsv.
# From research/R in mariner_env on EC2 run
# Rscript 65_gst_runs/section_65ga02_depth.R

suppressPackageStartupMessages(library(Rsamtools))
source("65_gst_runs/input_tables.R")
source("66_noncg/GST_fragments.R")
lib <- gst_libraries()
limit <- 15L
chunk <- 500000L
stopifnot(workers>=1L)

# 1. The recorded full-library normalization halves the number of ends
# with MAPQ at least 15. A half integer is possible. Do not require
# the proper-pair bit or remove duplicate alignments in this denominator.
# Tally the other flag conditions separately for the P90 diagnostic.
end_counts <- function(path) {
  input <- BamFile(path,index=character(),yieldSize=chunk)
  open(input)
  on.exit(close(input))
  param <- ScanBamParam(what=c("flag","mapq","rname","mrnm"))
  sums <- NULL
  repeat {
    x <- scanBam(input,param=param)[[1L]]
    if (!length(x$flag)) break
    bit <- function(mask) bitwAnd(x$flag,mask)!=0L
    primary <- !bit(0x100L) & !bit(0x800L)
    paired <- bit(0x1L)
    mapped <- !bit(0x4L)
    both <- paired & mapped & !bit(0x8L)
    inter <- both & as.integer(x$rname)!=as.integer(x$mrnm)
    # The BAM reader represents mapping quality on unmapped ends as
    # missing. Count and report those ends without propagating NA.
    quality <- !is.na(x$mapq) & x$mapq>=limit
    if (any(mapped & is.na(x$mapq))) stop("Mapped end with missing MAPQ in ",path)
    counts <- c(records=length(x$flag),records_q15=sum(quality),primary=sum(primary),
      no_mapq=sum(is.na(x$mapq)),unmapped_q15=sum(!mapped & quality),
      secondary=sum(bit(0x100L)),supplementary=sum(bit(0x800L)),duplicates=sum(bit(0x400L)),
      mapped=sum(mapped),read1=sum(bit(0x40L)),read2=sum(bit(0x80L)),
      proper=sum(bit(0x2L) & paired & mapped),both=sum(both),
      singletons=sum(paired & mapped & bit(0x8L)),inter=sum(inter),inter_q5=sum(inter & x$mapq>=5))
    if (is.null(sums)) sums <- counts else sums <- sums+counts
  }
  cat(basename(path),sums[["records_q15"]],"ends passing MAPQ\n")
  sums
}
ids <- order(lib$batch,lib$index)
ordered <- c(which(lib$sample_number==48L),ids[lib$sample_number[ids]!=48L])
p90 <- end_counts(lib$bam[ordered[1]])
print(p90)
others <- parallel::mclapply(lib$bam[ordered[-1]],end_counts,mc.cores=workers)
stopifnot(all(vapply(others,is.numeric,TRUE)))
flags <- as.data.frame(do.call(rbind,c(list(p90),others))[match(seq_len(nrow(lib)),ordered),])
flags$bam <- basename(lib$bam)
stopifnot(all(flags$mapped==lib$bam_mapped),all(flags$records==lib$bam_mapped+lib$bam_unmapped))
write_precise(flags,file.path(run_tables,"bam_flags.tsv"))
lib$records_q15 <- flags$records_q15
lib$diffbind_libsize <- lib$records_q15/2

# 2. A fragment is counted once using the positive-TLEN read's MAPQ.
# The strict version collapses identical endpoints at highest MAPQ.
# Fragment counts omit every non-autosomal chromosome.
np <- reticulate::import("numpy",convert=FALSE)
h5 <- reticulate::import("h5py",convert=FALSE)
fragment_depth <- function(i) {
  f <- h5$File(lib$h5[i],"r")
  on.exit(f$close())
  do.call(rbind,lapply(autosomes,function(chr) {
    q <- array_from_file(np$asarray(f[[paste0(chr,"/mapq")]]))
    unique <- array_from_file(np$asarray(f[[paste0(chr,"/unique")]]))
    stopifnot(length(unique)==length(q))
    data.frame(track=lib$track[i],chrom=chr,frag_all=length(q),frag_q15=sum(q>=limit),
               frag_q30u=sum(q>=30L & unique))
  }))
}
by_chr <- do.call(rbind,lapply(seq_len(nrow(lib)),fragment_depth))
totals <- rowsum(by_chr[c("frag_all","frag_q15","frag_q30u")],by_chr$track,reorder=FALSE)
stopifnot(identical(rownames(totals),lib$track))
lib <- cbind(lib,totals)
pairs <- read_gst("read_pairs.tsv")
stopifnot(all(lib$frag_all==pairs$positive_tlen))
print(lib[c("track","bam_mapped","diffbind_libsize","frag_all","frag_q15","frag_q30u")])
write_precise(by_chr,file.path(run_tables,"depth_by_chr.tsv"))
write_precise(lib,file.path(run_tables,"library_size.tsv"))
cat("Saved read and fragment denominators in",run_tables,"\n")
