# 64_atac/section_64l_read_pair_models.R
# How much does counting overlapping reads instead of pairs increase the number of calls?
# Unit    One full-width position across twelve biological libraries, including or excluding chrX/Y.
# Inputs  64a index totals, 64b laboratory labels and 64g direct alignment count matrices.
# Outputs 64_atac/read_models/{reported,bed}/ 16 DESeq2 fits, size_factors.tsv and by_unit.tsv.
# From research/R in R_env run   Rscript 64_atac/section_64l_read_pair_models.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("64_atac/accessibility_models.R")
choice <- Sys.getenv("ATAC_COORDINATES","reported")
stopifnot(choice %in% c("reported","bed"))
folder <- "64_atac/tables"
out <- file.path("64_atac/read_models",choice)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
depth <- read.delim(file.path(folder,"libsizes.tsv"))
index <- read.delim(file.path(folder,"idxstats_mapped.tsv"))
lab <- readRDS(file.path(folder,"reports.rds"))$full
matrices <- readRDS(file.path(folder,"alignment_matrices.rds"))
ids <- samples$library
stopifnot(identical(index$library,ids),identical(depth$library,ids))
meta <- data.frame(row.names=ids,geno=factor(samples$genotype,levels=c("ctrl","mut")))

# 1. The historical featureCounts matrix and the direct R read
# assignments agree. In bed mode the first base included in error
# is removed. The peak identity and all samples remain fixed.
measurement <- if (choice=="reported") matrices[c("reads","frags")] else
  list(reads=matrices$bed_reads,frags=matrices$bed_frags)
stopifnot(identical(colnames(measurement$reads),ids),identical(colnames(measurement$frags),ids),
   identical(rownames(measurement$reads),paste0("r",lab$rid)),
   identical(rownames(measurement$frags),paste0("r",lab$rid)))
areas <- list(all=rep(TRUE,nrow(lab)),autosomal=!lab$Peak_Chr %in% c("chrX","chrY"))
print(table(areas$autosomal))
print(colSums(measurement$reads)/colSums(measurement$frags))

# 2. Changing read unit while holding the biological samples and
# size factors fixed isolates its statistical effect. Use the
# arithmetic mean normalization of the DiffBind-style comparison.
sizes <- list(idxstats_mapped=index$mapped,q15_all=depth$reads_q15_all,
  q15_proper=depth$reads_q15_proper_all,
  as_run_guess=ifelse(samples$date==250310,depth$reads_q15_all,depth$reads_q15_proper_all))
scales <- lapply(sizes,mean_one)
write_precise(data.frame(library=ids,scales),file.path(out,"size_factors.tsv"))
first <- fit_accessibility(measurement$reads,meta,~geno,scales$idxstats_mapped,contrast=TRUE)
print(head(first$values))
print(accessibility_calls(first,lab))

# 3. A different tested region universe changes the dispersion trend
# and the multiplicity correction. Refit each one before comparing.
calls <- list()
for (scale in names(scales)) for (unit in names(measurement)) for (region in names(areas)) {
  include <- areas[[region]]
  M <- measurement[[unit]][include,,drop=FALSE]
  tag <- paste(scale,unit,region,sep="_")
  fit <- if (tag=="idxstats_mapped_reads_all") first else
    fit_accessibility(M,meta,~geno,scales[[scale]],contrast=TRUE)
  saveRDS(fit,file.path(out,paste0(tag,".rds")))
  summary <- accessibility_calls(fit,lab[include,])
  calls[[tag]] <- data.frame(libsize=scale,counts=unit,regions=region,
    summary[c("N","sig","up","down","up_share","lab_sig")],both_same_sign=summary$both_sig_same_dir,
    lab_only=summary$lab_only,new_only=summary$new_only)
  cat(tag,summary$sig,"significant calls\n")
}
results <- do.call(rbind,calls)
a <- which(results$counts=="reads")
b <- which(results$counts=="frags")
stopifnot(all(results$libsize[a]==results$libsize[b]),all(results$regions[a]==results$regions[b]))
results$reads_over_frags <- NA_real_
results$reads_over_frags[a] <- results$sig[a]/results$sig[b]
print(results)
write_precise(results,file.path(out,"by_unit.tsv"))
cat("Saved the read and pair fits in",out,"\n")
