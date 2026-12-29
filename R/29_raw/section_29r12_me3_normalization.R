# 29_raw/section_29r12_me3_normalization.R
# How does the H3K27me3 measurement depend on the depth or reference scale?
# Unit    a library-specific scale factor or training reference quantile
# Inputs  29r11 raw depth, disjoint 10 kb tile counts and two reference peak populations
# Outputs 29_raw/tables/precision/ raw_*_normalization.tsv, thresholds and unrounded reference data
# From research/R in mariner_env run
# Rscript 29_raw/section_29r12_me3_normalization.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_raw/me3_panels.R")
out <- raw_space
probabilities <- c(.05,.10,.25,.50)

# 29r12.1  Compare total-depth offsets with a disjoint TMM background ----
# TMM here uses the full filtered library depths and no precision
# weights. It sees only the complete, unmasked and unselected 10 kb
# bins, including zero bins retained by the original count input.
calibrate <- function(age,mode) {
  s <- age_samples(age)
  bg <- fread(file.path(out,paste0(age,"_background_",mode,".tsv.gz")))
  stopifnot(all(bg$end-bg$start==10000L),nrow(bg)==191429L)
  counts <- as.matrix(bg[,s$key,with=FALSE])
  depth <- s[[mode]]
  factor <- calcNormFactors(counts,lib.size=depth,method="TMM",doWeighting=FALSE)
  stopifnot(abs(prod(factor)-1)<1e-10)

  # 29r12.2  Compare the historical late peaks to a disjoint subset ----
  # Match each reference median's geometric scale to the depth scale
  # for use as a GLM exposure. Retain the original unscaled medians
  # for questions about reaching a specified level of signal.
  ref <- me3_counts(age,mode,"reference",s)
  base <- !ref$regions$held
  clean <- base & !ref$regions$near_active
  stopifnot(sum(base)==11393L,sum(clean)>10000L)
  primary <- apply(ref$counts[base,],2L,median)
  disjoint <- apply(ref$counts[clean,],2L,median)
  stopifnot(all(primary>0),all(disjoint>0))
  scale_median <- function(x) x/exp(mean(log(x/depth)))
  table <- data.table(stage=age,mode=mode,sample=s$key,depth=depth,tmm=factor*depth,
        historical=scale_median(primary),historical_disjoint=scale_median(disjoint),
        median_ref=primary,median_disjoint=disjoint)
  setnames(table,"sample","key")

  # 29r12.3  Set the endpoint benchmark using control libraries alone ----
  # A count of 1 on this scale equals that library's median signal
  # in the reference. Each peak contributes its mean across controls.
  sets <- list(primary=base,disjoint=clean)
  limits <- distribution <- list()
  for (name in names(sets)) {
    keep <- sets[[name]]
    reference <- if (name=="primary") primary else disjoint
    relative <- sweep(ref$counts[keep,],2L,reference,"/")
    values <- rowMeans(relative[,s$condition=="ctrl"])
    limits[[name]] <- data.table(stage=age,mode=mode,reference=name,n=sum(keep),quantile=probabilities,
                                  cutoff=quantile(values,probabilities,names=FALSE))
    distribution[[name]] <- data.table(landmark=rownames(relative),control_mean=values)
  }
  list(scales=table,thresholds=rbindlist(limits),reference=distribution)
}
for (age in age_sets) {
  calibration <- setNames(lapply(count_modes,function(mode)calibrate(age,mode)),count_modes)
  normalizations <- rbindlist(lapply(calibration,"[[","scales"))
  thresholds <- rbindlist(lapply(calibration,"[[","thresholds"))
  print(normalizations)
  print(thresholds)
  prefix <- paste0("raw_",age,"_")
  saveRDS(calibration,file.path(out,paste0(prefix,"calibration.rds")))
  write_me3_results(normalizations,paste0(prefix,"normalization.tsv"))
  write_me3_results(thresholds,paste0(prefix,"thresholds.tsv"))
}
cat("Saved exposure scales and reference distributions under",out,"\n")
