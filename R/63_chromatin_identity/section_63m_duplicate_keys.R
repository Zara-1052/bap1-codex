# 63_chromatin_identity/section_63m_duplicate_keys.R
# Is the RING1B duplicate burden local, and does template orientation matter?
# Unit    One pair observed at both ends in the Bap1 interval or chr14 at 30–35 Mb.
# Inputs  63a BAMs and 63g fresh whole-genome realignments.
# Outputs 63_chromatin_identity/tables/{duplicate_diagnostics,dup_check,paired_counts}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63m_duplicate_keys.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/mate_endpoints.R")
out <- "63_chromatin_identity/tables"
bams <- subset(read.delim(file.path(out,"libraries.tsv")),source=="bam")
fq <- read.delim(file.path(out,"fastq_counts.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The first two RING1B preparations motivated a direct diagnostic.
# Here the window is the full 24 kb span, including gaps between flanks.
diagnostic <- lapply(c("RING1B_260810_i1_ctrl","RING1B_260810_i2_mut"),function(id) {
  path <- bams$path[bams$library==id]
  x <- scan_interval(path,"chr14",31243400L-2500L,31267400L+2500L,
                     c("flag","pos","mpos","isize","mrnm","mapq"),"MQ")
  eligible <- bitwAnd(x$flag,2304L+4L)==0L & bitwAnd(x$flag,64L)>0L & x$mapq>=30L
  proper <- bitwAnd(x$flag,2L)>0L
  start <- pmin(x$pos,x$mpos)-1L
  span <- abs(x$isize)
  mid <- start+span%/%2L
  use <- eligible & proper & x$mrnm=="chr14" & span>=1L & span<=2000L &
         mid>=31243400L & mid<31267400L
  has_mq <- 0L
  if (!is.null(x$tag$MQ)) {
    has_mq <- sum(eligible & !is.na(x$tag$MQ))
    use <- use & (is.na(x$tag$MQ) | x$tag$MQ>=30L)
  }
  keys <- data.frame(start=start[use],span=span[use],reverse=bitwAnd(x$flag[use],16L)>0L)
  data.frame(library=id,aud_raw=nrow(keys),aud_key_start_tlen=nrow(unique(keys[1:2])),
    key_start_tlen_strand=nrow(unique(keys)),n_not_proper=sum(eligible & !proper),
    has_MQ_tag=has_mq,n_r1=sum(eligible),tlen0=sum(eligible & span==0L))
})
diagnostic <- do.call(rbind,diagnostic)
print(diagnostic)
write_precise(diagnostic,file.path(out,"duplicate_diagnostics.tsv"))

# 2. Fewer distinct templates also appear across the much larger
# chromosome 14 sample. Compare two other adult marks for scale.
panel <- subset(bams,mark=="RING1B" | (mark %in% c("GST-MeCP2","H2AZub") & stage=="adult"))
duplicates <- parallel::mclapply(seq_len(nrow(panel)),function(i) duplication_sample(panel[i,]),
                                 mc.cores=workers)
stopifnot(all(vapply(duplicates,is.data.frame,TRUE)))
duplicates <- do.call(rbind,duplicates)
print(aggregate(dup_frac~mark,duplicates,function(x) c(min=min(x),mean=mean(x),max=max(x))))
write_precise(duplicates,file.path(out,"dup_check.tsv"))

# 3. Require both alignments within a padded interval and reconstruct
# the outer ends. The orientation-aware key (st) distinguishes opposite
# strands of a duplex. The ns key combines identical endpoints.
primary <- subset(bams,mark %in% c("RING1B","ATAC") | (mark=="H3K27me3" & stage=="P12"))
local <- data.frame(library=fq$library,path=file.path("63_chromatin_identity/alignments",fq$library,"full.bam"))
checks <- rbind(primary[c("library","path")],local)
measured <- parallel::mclapply(checks$path,count_both_windows,mc.cores=workers)
failed <- which(!vapply(measured,is.data.frame,TRUE))
if (length(failed)) stop(checks$library[failed[1]]," ",measured[[failed[1]]])
pairs <- cbind(checks,do.call(rbind,measured))
print(pairs[c("library","raw_core","ns_core","st_core","lw_dup_ns","lw_dup_st")])
write_precise(pairs,file.path(out,"paired_counts.tsv"))
cat(nrow(pairs),"paired-end recounts and",nrow(duplicates),"read-one checks saved to",out,"\n")
