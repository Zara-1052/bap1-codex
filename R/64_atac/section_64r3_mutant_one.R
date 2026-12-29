# 64_atac/section_64r3_mutant_one.R
# How much would the pooled contrasts move if the atypical ATACmut1 were left out?
# Unit    An autosomal peak with measured Q15 proper fragments in the later realignments.
# Inputs  64d outer counts, 64g read totals, 64h adjusted contrasts and 64r2 chr8 flags.
# Outputs 64_atac/mutant_one/<universe>/{sensitivity.tsv,regions.tsv.gz} and two adjusted fits.
# From research/R in R_env run   Rscript 64_atac/section_64r3_mutant_one.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("64_atac/accessibility_models.R")
# The audit rescaled each vector to a geometric mean of one.
# DiffBind's library-size option instead divides by the arithmetic
# mean. Use ATAC_DIVISOR=arithmetic to test this choice separately
# in 64_atac/arithmetic, including the sensitivity scales.
divisor <- Sys.getenv("ATAC_DIVISOR","geometric")
stopifnot(divisor %in% c("geometric","arithmetic"))
normalize <- if (divisor=="arithmetic") mean_one else geometric_one
root <- if (divisor=="arithmetic") "64_atac/arithmetic" else "64_atac"
cat("Dividing the supplied size vectors by their",divisor,"mean\n")
universe <- Sys.getenv("ATAC_UNIVERSE","fullpeak")
stopifnot(universe %in% c("fullpeak","bed_full"))
folder <- "64_atac/tables"
out <- file.path(root,"mutant_one",universe)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
counts <- read.delim(file.path(folder,paste0("counts_",universe,"_q15.tsv.gz")))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
samples <- read.delim(file.path(folder,"libraries.tsv"))
flags <- read.delim("64_atac/regional/ancestry_flags.tsv.gz")
stopifnot(identical(names(counts)[-1],samples$library),identical(depth$library,samples$library))
i <- match(counts$rid,flags$rid)
stopifnot(!anyNA(i),!anyDuplicated(i))
d <- flags[i,c("rid","chr","start","end","chr8_30_72")]

# 1. Keep the same tested peaks and the date adjustment. Section
# 67n identifies unusual sequence and chromatin in this library.
# This sensitivity was suggested by those results. It does not
# identify the original BAMs or justify changing a sample label.
use <- samples$library!="ATACmut1"
ids <- samples$library[use]
M <- as.matrix(counts[ids])
rownames(M) <- as.character(counts$rid)
meta <- data.frame(genotype=factor(samples$genotype[use],levels=c("ctrl","mut")),
                   date=factor(samples$date[use]),row.names=ids)
print(table(meta$date,meta$genotype))
scales <- list(diffbind_full_library=normalize(depth$reads_q15_all[use]/2),
               RLE_peaks=normalize(DESeq2::estimateSizeFactorsForMatrix(M)))

# 2. Refit size factors, dispersions and independent filtering in
# the 5 versus 6 subset. Compare each call with the corresponding
# twelve-library fitted result, retaining changed IDs.
summaries <- regions <- list()
for (scale in names(scales)) {
  before <- readRDS(file.path(root,"models",universe,paste0(scale,"+date.rds")))
  after <- fit_accessibility(M,meta,~date+genotype,scales[[scale]])
  stopifnot(identical(before$rows,after$rows),identical(after$rows,rownames(M)))
  saveRDS(after,file.path(out,paste0(scale,".rds")))
  x <- before$values
  y <- after$values
  first <- !is.na(x$padj) & x$padj<.05
  last <- !is.na(y$padj) & y$padj<.05
  z <- data.frame(scale,d,first,last,original=x$log2FoldChange,reduced=y$log2FoldChange,
                  original_q=x$padj,reduced_q=y$padj)
  z$delta <- z$reduced-z$original
  regions[[scale]] <- z
  for (area in c("all","chr8_30_72","outside")) {
    rows <- switch(area,all=rep(TRUE,nrow(z)),chr8_30_72=z$chr8_30_72,outside=!z$chr8_30_72)
    summary <- with(z[rows,],data.frame(universe,scale=scale[1L],area,n=sum(rows),
      original=sum(first),reduced=sum(last),lost=sum(first & !last),new=sum(!first & last),
      retained=sum(first & last),opposite=sum(first & last & sign(original)!=sign(reduced)),
      share_before=mean(original[first]>0),share_after=mean(reduced[last]>0),
      median_delta=median(delta,na.rm=TRUE),median_absolute_change=median(abs(delta),na.rm=TRUE),
      absolute_p95=quantile(abs(delta),.95,na.rm=TRUE,names=FALSE)))
    stopifnot(nrow(summary)==1L,summary$n==sum(rows))
    summaries[[paste(scale,area)]] <- summary
  }
}
summary <- do.call(rbind,summaries)
print(summary)
write_precise(summary,file.path(out,"sensitivity.tsv"))
write_precise(do.call(rbind,regions),file.path(out,"regions.tsv.gz"))
cat("Saved ATACmut1 omission as a separate sensitivity in",out,"\n")
