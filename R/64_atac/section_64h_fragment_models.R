# 64_atac/section_64h_fragment_models.R
# Does the excess of accessibility gains persist under alternative normalization scales?
# Unit    An autosomal peak and each of the twelve adult ATAC libraries.
# Inputs  64b test universes, 64d outer-fragment counts and 64g BAM library sizes.
# Outputs 64_atac/models/<universe>/ fit matrices, effects, size factors, summary and calibration.
# From research/R in R_env run   Rscript 64_atac/section_64h_fragment_models.R

suppressPackageStartupMessages({library(DESeq2);library(edgeR);library(data.table)})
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
stopifnot(universe %in% c("fullpeak","summit","bed_full"))
out <- file.path(root,"models",universe)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
set.seed(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
fragments <- read.delim(file.path(folder,"library_stats.tsv"))
bin_counts <- fread(file.path(folder,"counts_bins10k_q15.tsv.gz"),data.table=FALSE)
peaks <- fread(file.path(folder,paste0("counts_",universe,"_q15.tsv.gz")),data.table=FALSE)
lab_name <- if (universe=="bed_full") "fullpeak" else universe
lab <- fread(file.path(folder,paste0("universe_",lab_name,"_autosomal.tsv.gz")),data.table=FALSE)
ids <- samples$library
stopifnot(identical(peaks$rid,lab$rid),identical(ids,depth$library),identical(ids,fragments$library),
          identical(names(peaks)[-1],ids),identical(names(bin_counts)[-1],ids))

# 1. Library IDs fix the column order. The coefficient compares
# mutant with control, optionally adjusting for the two collection dates.
M <- as.matrix(peaks[ids])
rownames(M) <- peaks$rid
B <- as.matrix(bin_counts[ids])
meta <- data.frame(genotype=factor(samples$genotype,levels=c("ctrl","mut")),
                   date=factor(samples$date),row.names=ids)
print(table(meta$date,meta$genotype))
print(M[1:2,])

# 2. Each scale makes a different stability assumption. In the
# background-bin alternative, the TMM adjustment uses bins with
# >=120 observations pooled over all libraries, including peak bins.
# Multiply that adjustment by totals from *all* bins, as originally fit.
background <- rowSums(B)>=120L
tmm <- function(x) edgeR::calcNormFactors(edgeR::DGEList(x),method="TMM")$samples$norm.factors
scales <- list(
  diffbind_full_library=normalize(depth$reads_q15_all/2),
  full_library_minus_chrM=normalize((depth$reads_q15_all-depth$reads_q15_chrM)/2),
  autosomal_fragments=normalize(fragments$q15),
  reads_in_peaks=normalize(colSums(M)),
  RLE_peaks=normalize(DESeq2::estimateSizeFactorsForMatrix(M)),
  TMM_peaks=normalize(colSums(M)*tmm(M)),
  TMM_bins10k=normalize(colSums(B)*tmm(B[background,])))
factors <- data.frame(scales,library=ids,row.names=NULL)
print(factors)
write_precise(factors,file.path(out,"size_factors.tsv"))
write_precise(data.frame(rid=bin_counts$rid,eligible=background),file.path(out,"bin_filter.tsv.gz"))

# 3. Fit one normalization and design before extending the test.
# The local dispersion trend, Wald statistic and independent filtering
# are part of the historical DESeq2 implementation. Inspect the
# threshold and first unrounded row before consulting any call total.
first <- fit_accessibility(M,meta,~genotype,scales$diffbind_full_library)
print(first$threshold)
print(head(first$values))
summaries <- list()
reported <- data.frame(rid=peaks$rid)
for (name in names(scales)) {
  for (design in c("~genotype","~date+genotype")) {
    label <- paste0(name,if (design=="~genotype") "" else "+date")
    fit <- if (label=="diffbind_full_library") first else
      fit_accessibility(M,meta,as.formula(design),scales[[name]])
    saveRDS(fit,file.path(out,paste0(label,".rds")))
    record <- accessibility_calls(fit,lab)
    s <- log2(scales[[name]])
    offset <- mean(s[meta$genotype=="mut"])-mean(s[meta$genotype=="ctrl"])
    summaries[[label]] <- data.frame(universe,size_factors=name,design,record,
      pct_up=100*record$up/nrow(M),pct_down=100*record$down/nrow(M),sf_mut_over_ctrl_log2=offset)
    # The source exported 4 decimal effects and 4 significant digits
    # of adjusted P after replacing missing values with one.
    p <- fit$values$padj
    p[is.na(p)] <- 1
    reported[[paste0(label,"_lfc")]] <- round(fit$values$log2FoldChange,4)
    reported[[paste0(label,"_padj")]] <- signif(p,4)
    cat(label,record$up,"gains,",record$down,"losses\n")
  }
}
results <- do.call(rbind,summaries)
print(results[c("size_factors","design","up_share","median_lfc")])
write_precise(results,file.path(out,"de_summary.tsv"))
write_precise(reported,file.path(out,"de_calls.tsv.gz"))

# 4. Compare concentrations on the full-library scale. Each group
# value is the log2 of the arithmetic mean of normalized counts.
# Keep zero means as -Inf and report the finite comparison separately.
scaled <- sweep(M,2,scales$diffbind_full_library,"/")
calibration <- data.frame(rid=peaks$rid,my_conc_ctrl=log2(rowMeans(scaled[,meta$genotype=="ctrl"])),
  my_conc_mut=log2(rowMeans(scaled[,meta$genotype=="mut"])),lab_conc_ctrl=lab$Conc_ctrl,
  lab_conc_mut=lab$Conc_mut,lab_fold=lab$Fold,my_lfc_full=reported$diffbind_full_library_lfc)
valid <- with(calibration,is.finite(my_conc_ctrl) & is.finite(my_conc_mut))
print(with(calibration[valid,],c(ctrl=cor(my_conc_ctrl,lab_conc_ctrl),mut=cor(my_conc_mut,lab_conc_mut),
  contrast=cor(my_conc_mut-my_conc_ctrl,lab_conc_mut-lab_conc_ctrl))))
write_precise(calibration,file.path(out,"calibration.tsv.gz"))
cat("Saved",nrow(results),"models with full precision and historical exports to",out,"\n")
