# 28_redteam/section_28r04a_exact_lengths.R
# How much does reporting a 10 bp histogram distort the stated fragment classes?
# Unit    a distinct high-quality fragment in one autosome and library
# Inputs  adult 67r1 public Parquets and library key
# Outputs 28_redteam/tables/lengths_by_base.tsv.gz and per-chromosome audits
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r04a_exact_lengths.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("67_snp_blocks/fragment_queries.R")
out <- "28_redteam/tables"
key <- fread("67_snp_blocks/redteam/counts/inputs.tsv")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
key[,path:=file.path(work,"retained/fragments",paste0(srr,".parquet"))]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
print(key[,.(srr,library)])
stopifnot(!anyDuplicated(key$srr),all(file.exists(key$path)))

# 28r04a.1  Start before the 10 bp grouping ----
# The original allele-independent counts restricted to MAPQ at least 30,
# then removed repeated start and length pairs within chromosome.
# Preserve length 250 separately from 251–259, which share a histogram bin.
lengths_in_library <- function(i) {
  sample <- key[i]
  batches <- lapply(1:19,function(j) {
    pairs <- fragment_chromosome(sample$path,j)
    high <- unique(pairs[mapq>=30L,.(left,span)],by=c("left","span"))
    stopifnot(min(high$span)>0)
    high[,.(n=.N),by=span][,chrom:=paste0("chr",j)]
  })
  lengths <- rbindlist(batches)
  cat(sample$srr,sum(lengths$n),"accepted fragments\n")
  lengths[,srr:=sample$srr]
}
pieces <- parallel::mclapply(seq_len(nrow(key)),lengths_in_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.data.frame,TRUE))
if (length(bad)) stop(key$srr[bad[1]]," ",pieces[[bad[1]]])
by_chrom <- rbindlist(pieces)
print(by_chrom[srr==key$srr[1] & chrom=="chr1" & span %between% c(249L,260L)])
setorder(by_chrom,srr,chrom,span)
fwrite(by_chrom,file.path(out,"lengths_by_base.tsv.gz"),sep="\t")

# 28r04a.2  Identify exactly which lengths would move ----
audit <- by_chrom[,.(high=sum(n),at_250=sum(n[span==250L]),move_to_long=sum(n[span %between% c(251L,259L)])),
                   by=.(srr,chrom)]
print(audit[,.(high=sum(high),at_250=sum(at_250),move_to_long=sum(move_to_long))])
fwrite(audit,file.path(out,"length_audit.tsv"),sep="\t")
cat("Saved lengths and chromosome totals in",out,"\n")
