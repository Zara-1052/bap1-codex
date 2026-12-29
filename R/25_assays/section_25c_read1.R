# 25_assays/section_25c_read1.R
# Do read-1-only assignments recover the two-mate counts for the same BAM?
# Unit: one proper, primary read 1, then a unique autosomal endpoint pair.
# Inputs: 20a P12 H2AK119ub and adult RING1B BAMs, 25a class labels.
# Outputs: tables/read1/ instrument or SRA prefix totals, pre-filter
# denominators and 32 class-by-overlay counts with and without duplicates.
# Working directory: research/R
# Rscript 25_assays/section_25c_read1.R

library(data.table)
setDTthreads(1L)
suppressPackageStartupMessages(library(Rsamtools))
source("22_ubiquitin/bin_annotations.R")
out <- "25_assays/tables/read1"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
registry <- fread("20_fragments/tables/local_bams.tsv")[
  assay=="Ring1B" | (assay=="H2AK119ub" & stage=="P12")]
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) registry <- registry[sample %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(registry)>0L)
masks <- lapply(mouse_autosomes,function(chr)
  readRDS(file.path("25_assays/tables/masks",paste0(chr,".rds"))))
min_quality <- 30L
block_size <- 250000L

# 25c.1  Start with the BAM in genomic order ----
# These are the -f 0x42 and -F 0x904 checks expressed by name. The
# quality threshold is for read 1. Keep duplicates for the first tally.
required <- scanBamFlag(isProperPair=TRUE,isFirstMateRead=TRUE,isUnmappedQuery=FALSE,
                        isSecondaryAlignment=FALSE,isSupplementaryAlignment=FALSE)
fields <- c("qname","flag","mapq","rname","mrnm","pos","mpos","isize")
parameters <- ScanBamParam(what=fields,flag=required,mapqFilter=min_quality)
print(registry[,.(sample,assay,stage,gt)])
count_read1 <- function(path) {
  file <- BamFile(path,yieldSize=block_size)
  open(file)
  on.exit(close(file))
  frames <- prefixes <- diagnostics <- list()
  repeat {
    b <- scanBam(file,param=parameters)[[1L]]
    if (!length(b$flag)) break
    i <- length(frames)+1L
    stopifnot(all(bitwAnd(b$flag,66L)==66L),all(bitwAnd(b$flag,2308L)==0L),all(b$mapq>=min_quality))

    # Splitting an Illumina read name at "." alone retains the entire
    # read name. Collapse at the instrument delimiter as well. This gives
    # exactly the same totals as coalescing the old large dictionary.
    initial <- sub("\\..*$","",b$qname)
    compact <- sub(":.*$","",initial)
    prefixes[[i]] <- data.table(prefix=compact)[,.N,by=prefix]
    ch <- match(as.character(b$rname),mouse_autosomes)
    same_chromosome <- as.character(b$rname)==as.character(b$mrnm)
    autosome <- !is.na(ch) & same_chromosome
    diagnostics[[i]] <- data.table(records=length(ch),nonauto=sum(is.na(ch)),
       mate_other=sum(!same_chromosome),zero=sum(autosome & b$isize==0L),
       names_shortened=sum(initial!=compact))
    # The leftmost read may be the mate. Both SAM positions start at
    # one. Retain absolute outer span, recording every zero exclusion.
    left <- ifelse(b$isize>0L,b$pos,b$mpos)-1L
    keep <- autosome & b$isize!=0L
    frames[[i]] <- data.table(ch=ch[keep],left=left[keep],span=abs(b$isize[keep]))
  }
  all <- rbindlist(frames)
  stopifnot(all(all$left>=0),all(all$span>0))
  metadata <- rbindlist(diagnostics)[,lapply(.SD,sum)]
  totals <- rbindlist(prefixes)[,.(n=sum(N)),by=prefix]
  stopifnot(sum(totals$n)==metadata$records)
  list(records=all,metrics=metadata,prefix=totals)
}

# 25c.2  Collapse duplicate endpoints only after collecting all blocks ----
# Query names and proper-read depth include sex chromosomes. The counts
# and the midpoint labels below refer to autosomes only.
for (i in seq_len(nrow(registry))) {
  row <- registry[i]
  cat(format(Sys.time()),"Reading",row$sample,"\n")
  bam <- count_read1(row$bam)
  records <- bam$records
  setorder(records,ch,left,span)
  indices <- split(seq_len(nrow(records)),records$ch)
  cells <- list()
  for (j in 1:19) {
    d <- records[indices[[as.character(j)]]]
    midpoint <- d$left+d$span%/%2L
    keep <- c(TRUE,diff(d$left)!=0L | diff(d$span)!=0L)
    key <- as.integer(masks[[j]][midpoint%/%50L+1L])%%32L
    cells[[j]] <- data.table(chrom=mouse_autosomes[j],cell=0:31,
        raw=tabulate(key+1L,32L),unique=tabulate(key[keep]+1L,32L))
  }
  classes <- rbindlist(cells)
  stopifnot(sum(classes$raw)==nrow(records))
  summary <- cbind(sample=row$sample,bam$metrics,autosomes=nrow(records),unique=sum(classes$unique))
  print(summary)
  print(bam$prefix)
  saveRDS(list(summary=summary,prefix=bam$prefix,classes=classes),
          file.path(out,paste0(row$sample,".rds")))
  rm(records,bam,indices)
  gc()
}
cat("Saved read-1 measurements in",out,"\n")
