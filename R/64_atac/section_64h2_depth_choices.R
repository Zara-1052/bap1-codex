# 64_atac/section_64h2_depth_choices.R
# Could date-specific processing or counting both mates explain the concentration offset?
# Unit    One autosomal full peak and one biological library.
# Inputs  64d fragment counts, 64g MAPQ-restricted library sizes and 64b concentrations.
# Outputs 64_atac/models/<universe>/{de_extra,per_library_offsets,frip,by_date}.tsv and three fits.
# From research/R in R_env run   Rscript 64_atac/section_64h2_depth_choices.R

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
folder <- "64_atac/tables"
universe <- Sys.getenv("ATAC_UNIVERSE","fullpeak")
stopifnot(universe %in% c("fullpeak","bed_full"))
out <- file.path(root,"models",universe)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
peaks <- read.delim(file.path(folder,paste0("counts_",universe,"_q15.tsv.gz")))
lab <- read.delim(file.path(folder,"universe_fullpeak_autosomal.tsv.gz"))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
samples <- read.delim(file.path(folder,"libraries.tsv"))
fragments <- read.delim(file.path(folder,"library_stats.tsv"))
ids <- samples$library
M <- as.matrix(peaks[ids])
meta <- data.frame(row.names=ids,genotype=factor(samples$genotype,levels=c("ctrl","mut")))
stopifnot(identical(peaks$rid,lab$rid),identical(depth$library,ids),identical(fragments$library,ids))

# 1. The historical March BAM names suggest all reads while the
# July names suggest proper pairs. The originals are missing, so
# use this mixed definition explicitly as an assumption.
all <- depth$reads_q15_all/2
proper <- depth$reads_q15_proper_all/2
guessed <- ifelse(samples$date==250310,all,proper)
ratio <- log2(mean(all)/exp(mean(log(all))))
cat("Arithmetic versus geometric mean normalization adds",ratio,"log2 units\n")
print(data.frame(library=ids,all,proper,guessed))

# 2. The doubling approximation treats every fragment as if both
# mates hit the peak. Section 64j tests how that varies by width.
# It would also count the empty interior between mates twice.
settings <- c("guessed","doubled","proper")
results <- lapply(settings,function(label) {
  x <- if (label=="doubled") 2L*M else M
  size <- if (label=="proper") proper else guessed
  fit <- fit_accessibility(x,meta,~genotype,normalize(size))
  saveRDS(fit,file.path(out,paste0(label,".rds")))
  data.frame(variant=label,accessibility_calls(fit,lab))
})
results <- do.call(rbind,results)
print(results)
write_precise(results,file.path(out,"de_extra.tsv"))

# 3. Subtract the mean log2 signal of each peak before taking
# per-library medians. A coherent shift across peaks can give
# directional asymmetry even when many effects change both ways.
offset <- function(factors) {
  x <- log2(sweep(M+.5,2,factors,"/"))
  apply(x-rowMeans(x),2L,median)
}
offsets <- data.frame(library=ids,date=samples$date,offset_full_library=offset(all),
    offset_RLE=offset(DESeq2::estimateSizeFactorsForMatrix(M)),chrM_share_q15=depth$reads_q15_chrM/depth$reads_q15_all)
frip <- data.frame(library=ids,date=samples$date,genotype=meta$genotype,
  frags_in_peaks_q15=colSums(M),autosomal_frags_q15=fragments$q15,bam_pairs_q15=all,
  chrM_share_q15=offsets$chrM_share_q15,FRiP_autosomal=colSums(M)/fragments$q15,FRiP_vs_bam=colSums(M)/all)
# This historical FRiP sums peak assignments. A fragment touching
# two disjoint peaks counts twice. The independent assignment
# fraction in the verifier counts a pair only once in the numerator.
dates <- aggregate(cbind(offset_full_library,offset_RLE,FRiP_autosomal,FRiP_vs_bam,chrM_share_q15)~date+genotype,
  cbind(frip,offsets[c("offset_full_library","offset_RLE")]),mean)
print(dates)
write_precise(offsets,file.path(out,"per_library_offsets.tsv"))
write_precise(frip,file.path(out,"frip.tsv"))
write_precise(dates,file.path(out,"by_date.tsv"))
cat("Saved alternate depth and dose models in",out,"\n")
