# 67_snp_blocks/section_67r1b_quality.R
# How much does the low-MAPQ fraction depend on which occurrence of a duplicate is seen first?
# Unit    One endpoint pair in an adult public library, assigned to its midpoint megabase.
# Inputs  67r1 original per-bin counts and 37 paired fragment files.
# Outputs 67_snp_blocks/redteam/best_quality/{counts/mb_*,membership.tsv}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67r1b_quality.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/fragment_queries.R")
base <- "67_snp_blocks/redteam/counts"
out <- "67_snp_blocks/redteam/best_quality"
dir.create(file.path(out,"counts"),recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim(file.path(base,"inputs.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The initial low-quality proxy used the MAPQ of the first
# endpoint occurrence. Region occupancy was counted if *any* copy
# passed MAPQ 30. Keep both rules visible for every bin.
per_library <- function(row) {
  file <- paste0("mb_",row$srr,".tsv.gz")
  original <- read.delim(file.path(base,file))
  high <- integer(nrow(original))
  for (chr in 1:19) {
    x <- fragment_chromosome(row$path,chr)
    i <- which(original$chrom==paste0("chr",chr))
    # Collapse only after quality selection. This removes ambiguity
    # between depth categories without changing any biological labels.
    good <- x[x$mapq>=30L,]
    selected <- !duplicated(good,by=c("left","span"))
    midpoint <- good$left[selected]+good$span[selected]%/%2L
    high[i] <- tabulate(midpoint%/%1000000L+1L,nbins=length(i))
    stopifnot(sum(high[i])==sum(selected))
  }
  updated <- original
  updated$lowq <- updated$all_anyq-high
  additions <- original$lowq-updated$lowq
  if (any(additions<0 | updated$lowq<0)) stop("Negative endpoint count ",row$srr)
  data.table::fwrite(updated,file.path(out,"counts",file),sep="\t",quote=FALSE,nThread=1L)
  cat(row$srr,sum(additions),"endpoint pairs removed from the low-quality proxy\n")
  data.frame(srr=row$srr,original[c("chrom","mb","all_anyq")],first_low=original$lowq,
             any_high=high,all_low=updated$lowq,ambiguous=additions)
}
# 2. Only the proxy changes. For the remaining columns use the
# full original measurement in each of the 37 libraries.
rows <- parallel::mclapply(seq_len(nrow(libraries)),function(i) per_library(libraries[i,]),
                            mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(rows,is.data.frame,TRUE))
if (length(bad)) stop(libraries$srr[bad[1]]," ",rows[[bad[1]]])
counts <- do.call(rbind,rows)
print(colSums(counts[c("all_anyq","first_low","any_high","all_low","ambiguous")]))
write_precise(counts,file.path(out,"membership.tsv"))
cat("Saved the alternate MAPQ denominators to",out,"\n")
