# 29_polycomb/section_29a5_bam_identity.R
# Are the reconstructed P12 H3K27me3 and adult RING1B templates consistent with the original alignments?
# Unit    One complete template with a left endpoint inside a seeded 300 kb window.
# Inputs  29c09 BAM roster, 20b BAP1_PAIR_DIR, 04a chromosome lengths and the laboratory BAMs.
# Outputs 29_polycomb/tables/bam/ independent window assignments, source identities and direct checks.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a5_bam_identity.R

suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicAlignments)
  library(data.table)
})
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
out <- "29_polycomb/tables/bam"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
files <- fread("29_coding/tables/bam_sources.tsv")
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
original <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/bam_fragments")
sizes <- fread("04_reference/tables/sequence.tsv")
chrom <- paste0("chr",1:19)
bp <- setNames(sizes$length[match(chrom,sizes$chrom)],chrom)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29a5.1  Repeat the same independent 300 kb probes in every BAM ----
# The study reset the generator for each file. Draw exactly one
# left boundary per chromosome with a four-megabase margin.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(24895L)
low <- vapply(bp,function(n)as.integer(reticulate::py_to_r(rng$integers(4000000L,as.integer(n)-4000000L))),0L)
probe <- data.table(chrom,start=low,end=low+300000L)
write_precise(probe,file.path(out,"probe_windows.tsv"))
print(probe[1:3])

# 29a5.2  Join mates on the physical read name and CIGAR endpoints ----
# The right read can extend past the query. Add 65,536 bp of padding
# to recover it, then restrict by the leftmost *template* coordinate.
# Use orientation of read one and the lower of both MAPQ values.
reconstruct <- function(read,lo,hi) {
  flags <- read$flag
  left <- pmin(read$pos,read$mpos)-1L
  selected <- which(bitwAnd(flags,2L)!=0L & bitwAnd(flags,2316L)==0L & left>=lo & left<hi)
  x <- data.table(name=read$qname[selected],pos=read$pos[selected],mate=read$mpos[selected],
    right=read$pos[selected]-1L+cigarWidthAlongReferenceSpace(read$cigar[selected]),
    mapq=read$mapq[selected],flag=flags[selected],left=left[selected])
  first <- x[bitwAnd(flag,64L)!=0L]
  second <- x[bitwAnd(flag,128L)!=0L]
  stopifnot(!anyDuplicated(first$name),!anyDuplicated(second$name),setequal(first$name,second$name))
  second <- second[match(first$name,name)]
  stopifnot(all(first$pos==second$mate & first$mate==second$pos))
  result <- data.table(left=first$left,span=pmax(first$right,second$right)-first$left,
              mapq=pmin(first$mapq,second$mapq),fwd_r1=as.integer(bitwAnd(first$flag,16L)==0L))
  setorder(result,left,span,mapq,fwd_r1)
  result
}

# 29a5.3  Check every physical template in the 19 probes ----
# Keep the earlier product hash separate from the new 20b count
# and record its own inspected fields. No file is accepted on the
# strength of a completion marker.
check_bam <- function(i) {
  record <- files[i]
  id <- record$sample
  bam <- record$bam
  header <- scanBamHeader(bam)[[1L]]$targets
  stopifnot(all(header[chrom]==bp))
  target <- GRanges(chrom,IRanges(probe$start+1L,probe$end+65536L))
  param <- ScanBamParam(which=target,what=c("qname","pos","mpos","mapq","cigar","flag"))
  alignments <- scanBam(bam,param=param)
  columns <- c("ch","left","span","mapq","fwd_r1")
  path <- file.path(pairs,paste0(id,".parquet"))
  fragments <- as.data.table(read_parquet(path,columns))
  sizes <- findInterval(0:19,fragments$ch)
  details <- list()
  for (j in seq_along(alignments)) {
    lo <- probe$start[j]
    hi <- probe$end[j]
    direct <- reconstruct(alignments[[j]],lo,hi)
    index <- seq.int(sizes[j]+1L,sizes[j+1L])
    measured <- fragments[index][left>=lo & left<hi,!"ch"]
    if (nrow(measured)!=nrow(direct) || !all(as.matrix(measured)==as.matrix(direct))) {
      print(head(measured))
      print(head(direct))
      stop("Mismatched fragment records for ",id," ",chrom[j])
    }
    details[[j]] <- data.table(sample=id,chrom=chrom[j],rows=nrow(measured),fields=4L)
  }
  fragment_qc <- fread(file.path("20_fragments/tables/bam_counts",paste0(id,".tsv")))
  tab <- rbindlist(details)
  hash <- function(path)digest::digest(file=path,algo="sha256")
  ref <- file.path(original,paste0(id,".parquet"))
  observation <- cbind(record,fragment_qc[,.(records,proper_target=autosomes+sex_x+sex_y,autosomes,
                    mapq30,sex_x,sex_y,tlen_disagree=disagree_tlen,span_median=median_length)],
                    source_sha=hash(bam),product_sha=hash(ref),product_bytes=file.size(ref),n_check=sum(tab$rows))
  cat(id,"checked",sum(tab$rows),"autosomal pairs\n")
  list(detail=tab,summary=observation)
}
result <- parallel::mclapply(seq_len(nrow(files)),check_bam,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop("Inspect ",files$sample[bad[1]]," ",result[[bad[1]]])
write_precise(rbindlist(lapply(result,"[[","detail")),file.path(out,"probe_counts.tsv"))
write_precise(rbindlist(lapply(result,"[[","summary")),file.path(out,"bam_verified.tsv"))
cat("Saved",nrow(files),"BAM and template checks in",out,"\n")
