# 45_acquisition/section_45g_library_scaling.R
# Does the chromatin result depend on using the full unique fragment depth?
# Unit: all unmasked full 5 kb bins in one library, grouped by mark.
# Inputs: 46c midpoint grids, 03a artifact masks and mm10 gaps.
# Outputs: 45_acquisition/tables/{scales_base,scales_me1}.tsv, tmm_bins.rds.
# Working directory: research/R
# Rscript 45_acquisition/section_45g_library_scaling.R

suppressPackageStartupMessages(library(edgeR))
source("shared/external_sites.R")
source("shared/precision.R")
grids <- "46_ring_dna/grids"
libraries <- read.delim("46_ring_dna/tables/fragment_counts.tsv",na.strings="NA")
tables <- "45_acquisition/tables"
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
gap_file <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed")
autosomes <- paste0("chr",1:19)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[autosomes]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Use all complete bins after the three exclusions. Neither peak
# membership nor a minimum coverage test determines the scale factors.
landmarks <- external_landmarks(mariner)
gaps <- data.table::fread(gap_file,header=FALSE,select=1:3,col.names=c("chrom","start","end"),data.table=FALSE)
mask <- rbind(landmarks$cre,landmarks$artifact,gaps)
cleared <- function(chr) {
  start <- (seq_len(sizes[chr]%/%5000L)-1L)*5000L
  bins <- data.frame(chrom=chr,start,end=start+5000L)
  !overlaps_bed(bins,mask[mask$chrom==chr, ])
}
clean <- setNames(lapply(autosomes,cleared),autosomes)
saveRDS(clean,file.path(tables,"tmm_bins.rds"))
cat(sum(lengths(clean)),"complete bins,",sum(vapply(clean,sum,numeric(1))),"outside masks\n")

# 2. Collapse twenty 250 bp bins into one 5 kb bin. The total number of
# unique fragments on all autosomes remains the normalization denominator.
five_kb_counts <- function(sample) {
  by_chr <- lapply(autosomes,function(chr) {
    x <- readRDS(file.path(grids,sample,paste0(chr,".rds")))[,"unique"]
    bins <- matrix(x[seq_len(20L*length(clean[[chr]]))],nrow=20L)
    as.integer(colSums(bins)[clean[[chr]]])
  })
  unlist(by_chr,use.names=FALSE)
}
scale_mark <- function(meta) {
  counts <- vapply(meta$sample,five_kb_counts,integer(sum(vapply(clean,sum,numeric(1)))))
  stopifnot(identical(colnames(counts),meta$sample),all(colSums(counts)<=meta$unique),min(counts)>=0)
  info <- meta[c("sample","mark","gt","included","unique")]
  info$total_retained <- colSums(counts)
  info$bins <- nrow(counts)
  # Compare the balanced libraries with a second H3K4me3 analysis that
  # includes the older, unpaired control sample in both scaling and testing.
  sets <- list(main=meta$included)
  if (!all(meta$included)) sets$extra <- rep(TRUE,nrow(meta))
  records <- lapply(names(sets),function(scope) {
    use <- sets[[scope]]
    x <- info[use, ]
    for (method in c("TMM","TMMwsp")) {
      factors <- edgeR::calcNormFactors(counts[,use,drop=FALSE],lib.size=x$unique,method=method)
      stopifnot(identical(names(factors),x$sample),all(factors>0),abs(mean(log(factors)))<1e-6)
      x[[method]] <- unname(factors)
    }
    x$scope <- scope
    x
  })
  cat(meta$mark[1],ncol(counts),"libraries,",nrow(counts),"bins\n")
  do.call(rbind,records)
}

# 3. Separate the late H3K27me1 follow-up from the primary panel.
for (name in c("base","me1")) {
  meta <- libraries[libraries$set==name, ]
  by_mark <- split(meta,factor(meta$mark,levels=unique(meta$mark)))
  parts <- parallel::mclapply(by_mark,scale_mark,mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(parts,is.data.frame,TRUE))
  if (length(bad)) stop(names(by_mark)[bad[1]]," ",parts[[bad[1]]])
  scales <- do.call(rbind,parts)
  print(scales)
  write_precise(scales,file.path(tables,paste0("scales_",name,".tsv")))
}
cat("Saved both normalization methods in",tables,"\n")
