# 29_gene_links/section_29g06_local_slopes.R
# Do the summit-specific and regional H3K36 changes carry different information?
# Unit    an eligible site in each regional definition with repeat estimates from separate assay pairs
# Inputs  29g05 analysis populations and adult measurement columns from 03b
# Outputs 29_gene_links/tables/ ordinary and replicate-adjusted slopes, uncertainty and all chromosome refits
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g06_local_slopes.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/local_regression.R")
out <- link_root
local <- as.data.table(read_panel("ub","local"))
scopes <- c("training","holdout","all")
modes <- c("raw","local","extended")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29g06.1  Work through the training example first ----
# Broad is the paired genotype difference in the surrounding region.
# Extra is the additional change at the summit. Both are log2(1 +
# signal) differences. Neither is a kinetic measurement.
first <- readRDS(file.path(out,"scales_training_populations.rds"))$neighborhood
predictors <- paired_predictors(first,"k36me2",local)
adjust <- context_design(first,"local","neighborhood")
responses <- as.matrix(first[,.(me3_d,b_me3_d,focal_me3,rna_outcome)])
print(predictors[1L,,])
print(colnames(adjust))
fit <- local_slopes(predictors,responses,adjust)
print(fit$moment)
print(fit$signal)
print(fit$slopes)

# 29g06.2  Fit the regional and additional local effects together ----
# Each outcome uses the same fitted design. Remove outcomes made
# directly from the predictor itself. The adjusted series replaces
# the self-products with products across distinct pairs, which can
# reduce attenuation from within-site measurement variation.
regional_model <- function(definition,populations) {
  d <- populations[[definition]]
  tests <- list()
  for (mark in k36_marks) {
    lib <- paired_predictors(d,mark,local)
    targets <- measurement_targets(mark)
    y <- as.matrix(d[,..targets])
    stopifnot(all(is.finite(y)))
    for (mode in modes) {
      x <- context_design(d,mode,definition)
      estimated <- chromosome_slopes(lib,y,x,d$chrom)
      id <- data.table(definition,mark,mode)
      estimated$rows <- cbind(id,estimated$rows)
      tests[[paste(mark,mode,sep="_")]] <- estimated
    }
  }
  tests
}
for (scope in scopes) {
  prefix <- file.path(out,paste0("scales_",scope))
  populations <- readRDS(paste0(prefix,"_populations.rds"))
  fits <- parallel::mclapply(definitions,regional_model,populations=populations,mc.cores=workers)
  bad <- which(!vapply(fits,is.list,TRUE))
  if (length(bad)) stop(scope," ",definitions[bad[1]]," ",fits[[bad[1]]])
  names(fits) <- definitions
  estimates <- rbindlist(lapply(do.call(c,unname(fits)),"[[","rows"))
  print(estimates[mode=="local" & mark=="k36me2" & target=="me3_d" & effect %in% c("broad_corr","extra_corr"),
     .(definition,effect,n,slope,lo,hi,broad_reliability,extra_reliability)])
  saveRDS(fits,paste0(prefix,"_refits.rds"))
  write_precise(estimates,paste0(prefix,".tsv"))
}
cat("Saved local and broad models with every chromosome omission in",out,"\n")
