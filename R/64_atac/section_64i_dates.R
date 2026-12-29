# 64_atac/section_64i_dates.R
# Which changes keep their direction in independently collected animals?
# Unit    One autosomal full peak under a model trained within one collection.
# Inputs  64d outer fragments, 64g library sizes and 64h combined fits.
# Outputs 64_atac/replication/{by_date,heldout,reference_positive,pooled_selection,omit_control}.tsv
#         and eight unrounded DESeq2 fits. Use ATAC_UNIVERSE=bed_full for the coordinate repair.
# From research/R in R_env run   Rscript 64_atac/section_64i_dates.R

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
out <- file.path(root,if (universe=="fullpeak") "replication" else "replication_bed")
model <- file.path(root,"models",universe)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
peaks <- read.delim(file.path(folder,paste0("counts_",universe,"_q15.tsv.gz")))
ids <- samples$library
stopifnot(identical(ids,depth$library),identical(names(peaks)[-1L],ids))
M <- as.matrix(peaks[ids])
dates <- as.character(samples$date)
strategies <- c("diffbind_full_library","RLE_peaks")
days <- c("250310","250731")

# 1. Estimate normalization only on the included libraries. All
# models retain the full set of autosomal rows. Within either date
# a date term is unidentifiable, so fit just the genotype coefficient.
subset_fit <- function(use,scale,adjust=FALSE,retain_date=FALSE) {
  counts <- M[,use,drop=FALSE]
  meta <- data.frame(genotype=factor(samples$genotype[use],levels=c("ctrl","mut")),row.names=ids[use])
  if (adjust || retain_date) meta$date <- factor(dates[use])
  sf <- if (scale=="RLE_peaks") DESeq2::estimateSizeFactorsForMatrix(counts) else
           depth$reads_q15_all[use]/2
  fit_accessibility(counts,meta,if (adjust) ~date+genotype else ~genotype,normalize(sf))
}
summarize <- function(fit) {
  d <- fit$values
  significant <- !is.na(d$padj) & d$padj<.05
  up <- sum(significant & d$log2FoldChange>0)
  data.frame(N=nrow(d),sig=sum(significant),up,down=sum(significant & d$log2FoldChange<0),
    median_lfc=median(d$log2FoldChange,na.rm=TRUE),up_share=up/sum(significant))
}
fits <- summary <- list()
for (day in days) for (scale in strategies) {
  label <- paste(day,scale,sep="_")
  fit <- subset_fit(dates==day,scale)
  fits[[label]] <- fit$values
  summary[[label]] <- data.frame(date=day,size_factors=scale,summarize(fit))
  saveRDS(fit,file.path(out,paste0(label,".rds")))
  print(summary[[label]])
}
write_precise(do.call(rbind,summary),file.path(out,"by_date.tsv"))

# 2. The first audit used pooled-model calls to select peaks, and
# both dates then contributed to selection. Reproduce this historical
# diagnostic separately from testing in held-out animals.
pooled <- read.delim(file.path(model,"de_calls.tsv.gz"),check.names=FALSE)
stopifnot(identical(pooled$rid,peaks$rid))
selected <- list()
for (scale in strategies) {
  a <- fits[[paste(days[1],scale,sep="_")]]$log2FoldChange
  b <- fits[[paste(days[2],scale,sep="_")]]$log2FoldChange
  chosen <- pooled[[paste0(scale,"+date_padj")]]<.05
  raw <- readRDS(file.path(model,paste0(scale,"+date.rds")))$values
  original <- !is.na(raw$padj) & raw$padj<.05
  selected[[scale]] <- data.frame(scale,all_spearman=cor(a,b,method="spearman",use="complete.obs"),
     selected=sum(chosen),same_sign=sum(sign(a[chosen])==sign(b[chosen]),na.rm=TRUE),
     unrounded=sum(original),rounding_changed=sum(chosen!=original))
}
write_precise(do.call(rbind,selected),file.path(out,"pooled_selection.tsv"))

# 3. Select on a single date. Preserve selected denominators even if
# the second estimate is absent, and count only observed sign matches.
# The reference reports a positive-effect fraction, which is different
# from agreement between two estimated signs.
held <- control <- list()
for (scale in strategies) for (from in days) {
  to <- setdiff(days,from)
  train <- fits[[paste(from,scale,sep="_")]]
  score <- fits[[paste(to,scale,sep="_")]]
  significant <- !is.na(train$padj) & train$padj<.05
  validation <- !is.na(score$padj) & score$padj<.05
  same <- sign(score$log2FoldChange)==sign(train$log2FoldChange)
  for (direction in c("up","down")) {
    tested <- significant & if (direction=="up") train$log2FoldChange>0 else train$log2FoldChange<0
    agree <- sum(same[tested],na.rm=TRUE)
    held[[paste(scale,from,direction)]] <- data.frame(scale,called_in=from,scored_in=to,direction,
      n_called=sum(tested),same_sign_in_other_date=agree,
      also_sig_same_sign_in_other_date=sum(validation[tested] & same[tested],na.rm=TRUE),
      median_lfc_other_date=median(score$log2FoldChange[tested],na.rm=TRUE),
      pct_same_sign=100*agree/sum(tested),missing_score=sum(tested & is.na(score$log2FoldChange)))
  }
  # The historical code changed missing adjusted P to one before
  # forming the comparison group. Preserve the observed-only version.
  weak <- is.na(train$padj) | train$padj>=.5
  observed <- !is.na(train$padj) & train$padj>=.5
  positive <- score$log2FoldChange>0
  control[[paste(scale,from)]] <- data.frame(scale,called_in=from,scored_in=to,n=sum(weak),
    observed=sum(observed),fraction_positive=mean(positive[weak],na.rm=TRUE),
    fraction_positive_observed=mean(positive[observed],na.rm=TRUE))
}
print(do.call(rbind,held))
write_precise(do.call(rbind,held),file.path(out,"heldout.tsv"))
write_precise(do.call(rbind,control),file.path(out,"reference_positive.tsv"))

# 4. ATACctrl6 had an atypical Bap1 measurement in an earlier
# screen. Omit this single control as a sensitivity without renaming
# any library. In pooled models preserve the collection date term.
omitted <- list()
for (group in c("250731_without_ctrl6","all_without_ctrl6")) for (scale in strategies) {
  pooled <- group=="all_without_ctrl6"
  use <- ids!="ATACctrl6" & (pooled | dates=="250731")
  label <- paste(group,scale,sep="_")
  fit <- subset_fit(use,scale,adjust=pooled,retain_date=TRUE)
  saveRDS(fit,file.path(out,paste0(label,".rds")))
  omitted[[label]] <- data.frame(subset=group,size_factors=scale,n_libraries=sum(use),summarize(fit))
}
print(do.call(rbind,omitted))
write_precise(do.call(rbind,omitted),file.path(out,"omit_control.tsv"))
cat("Saved per-date, holdout and control-omission results in",out,"\n")
