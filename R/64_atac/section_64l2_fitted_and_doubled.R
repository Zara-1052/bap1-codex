# 64_atac/section_64l2_fitted_and_doubled.R
# Do fitted library sizes or exactly doubled pairs explain the laboratory calls?
# Unit    A full laboratory interval and a control or mutant library.
# Inputs  64b report, 64g direct counts, 64k fitted factors and 64l index and guessed-scale fits.
# Outputs 64_atac/read_models/<coordinates>/{fitted_scale,fitted_calls,doubling,reads_per_pair}.tsv,
#         two DESeq2 fits using the fitted scale and two on twice the pair counts.
# From research/R in R_env run   Rscript 64_atac/section_64l2_fitted_and_doubled.R

suppressPackageStartupMessages({library(DESeq2);library(edgeR)})
source("shared/precision.R")
source("64_atac/accessibility_models.R")
choice <- Sys.getenv("ATAC_COORDINATES","reported")
stopifnot(choice %in% c("reported","bed"))
folder <- "64_atac/tables"
out <- file.path("64_atac/read_models",choice)
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
estimated <- read.delim(file.path(folder,"v7_fitted_sizefactors.tsv"))
index <- read.delim(file.path(folder,"idxstats_mapped.tsv"))
lab <- readRDS(file.path(folder,"reports.rds"))$full
counts <- readRDS(file.path(folder,"alignment_matrices.rds"))
ids <- samples$library
geno <- factor(samples$genotype,levels=c("ctrl","mut"))
meta <- data.frame(row.names=ids,geno=geno)
reads <- if (choice=="reported") counts$reads else counts$bed_reads
pairs <- if (choice=="reported") counts$frags else counts$bed_frags
stopifnot(identical(ids,estimated$library),identical(ids,index$library),
          identical(ids,colnames(pairs)),identical(dimnames(reads),dimnames(pairs)),
          identical(rownames(reads),paste0("r",lab$rid)))

# 1. Contrast the fitted size, the number of mapped reads, the sum
# of pair assignments in peaks and the TMM effective library size.
# Fix the laboratory scale at its historical five-decimal estimates
# in both runs. This isolates the single-base coordinate change.
tmm <- edgeR::calcNormFactors(edgeR::DGEList(pairs,lib.size=index$mapped))
sizes <- list(fitted_to_lab=estimated$s_fit_reads,idxstats_mapped=index$mapped,
              reads_in_peaks=colSums(pairs),TMM_peaks=index$mapped*tmm$samples$norm.factors)
offsets <- lapply(names(sizes),function(name) {
  s <- mean_one(sizes[[name]])
  effect <- mean(log2(s[geno=="mut"]))-mean(log2(s[geno=="ctrl"]))
  data.frame(scale=name,library=ids,size=s,log2_size=log2(s),mut_minus_ctrl=effect)
})
offsets <- do.call(rbind,offsets)
print(unique(offsets[c("scale","mut_minus_ctrl")]))
write_precise(offsets,file.path(out,"fitted_scale.tsv"))

# 2. Compare unrounded log10 adjusted probabilities between the
# laboratory report and this recount, flooring both at 1e-300
# before taking logs. The historical expression subset on LFC,
# leaving missing adjusted probabilities in three correlations.
diagnose <- function(fit,unit,scale) {
  x <- fit$values
  stopifnot(identical(fit$rows,paste0("r",lab$rid)))
  summary <- accessibility_calls(fit,lab)
  ok <- !is.na(x$log2FoldChange)
  a <- log10(pmax(x$padj,1e-300))
  b <- log10(pmax(lab$FDR,1e-300))
  both <- ok & is.finite(a) & is.finite(b)
  data.frame(counts=unit,scale,summary[c("N","sig","up","down","up_share","lab_sig")],
    both_same_sign=summary$both_sig_same_dir,lab_only=summary$lab_only,new_only=summary$new_only,
    r_padj_log10=cor(a[ok],b[ok]),nonmissing_effect=sum(ok),usable=sum(both),
    r_padj_complete=cor(a[both],b[both]))
}
fitted <- list()
for (unit in c("reads","frags")) {
  M <- if (unit=="reads") reads else pairs
  model <- fit_accessibility(M,meta,~geno,mean_one(sizes$fitted_to_lab),contrast=TRUE)
  saveRDS(model,file.path(out,paste0("fitted_to_lab_",unit,"_all.rds")))
  fitted[[paste("lab",unit)]] <- diagnose(model,unit,"fitted_to_lab")
  old <- readRDS(file.path(out,paste0("idxstats_mapped_",unit,"_all.rds")))
  fitted[[paste("index",unit)]] <- diagnose(old,unit,"idxstats_mapped")
}
summary <- do.call(rbind,fitted)
print(summary)
write_precise(summary,file.path(out,"fitted_calls.tsv"))

# 3. A pair touching a peak may contribute just one overlapping
# mate. Count each pair exactly twice and compare calls under the
# same date-dependent denominator as in section 64l.
ratio <- colSums(reads)/colSums(pairs)
print(ratio)
write_precise(data.frame(library=ids,reads_per_pair=ratio),file.path(out,"reads_per_pair.tsv"))
regions <- list(autosomal=!lab$Peak_Chr %in% c("chrX","chrY"),all=rep(TRUE,nrow(lab)))
scales <- read.delim(file.path(out,"size_factors.tsv"))
stopifnot(identical(ids,scales$library))
doubled <- list()
for (area in names(regions)) {
  keep <- regions[[area]]
  twice <- fit_accessibility(2L*pairs[keep,],meta,~geno,scales$as_run_guess,contrast=TRUE)
  saveRDS(twice,file.path(out,paste0("as_run_guess_twice_",area,".rds")))
  old <- function(unit) readRDS(file.path(out,paste0("as_run_guess_",unit,"_",area,".rds")))
  fits <- list(frags=old("frags"),twice=twice,reads=old("reads"))
  for (unit in names(fits)) {
    fit <- fits[[unit]]
    stopifnot(identical(fit$rows,rownames(pairs)[keep]))
    calls <- accessibility_calls(fit,lab[keep,])
    doubled[[paste(area,unit)]] <- data.frame(area,unit,calls)
  }
}
doubled <- do.call(rbind,doubled)
print(doubled[c("area","unit","sig","up","down")])
write_precise(doubled,file.path(out,"doubling.tsv"))
cat("Saved the fitted-size comparison and doubling test in",out,"\n")
