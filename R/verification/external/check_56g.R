# Rscript verification/external/check_56g.R
source("verification/core/compare.R")
source("shared/formats.R")
models <- readRDS("56_direction/tables/flank_models.rds")
# R QR and NumPy least squares estimate the projection over all 4096
# equal-weight motifs. Require exact base indicators. The other columns
# allow 1e-12 for the two decompositions of a full-rank design.
tests <- lapply(names(models),function(model) {
  d <- models[[model]]
  a <- read_npy(file.path("verification/external/iterations/57/shared",paste0(model,".npy")))
  stopifnot(identical(dim(d),dim(a)))
  colnames(a) <- colnames(d)
  compare_tables(as.data.frame(d),as.data.frame(a),model,
      numeric_fields=setdiff(colnames(d),c("intercept",grep("^left",colnames(d),value=TRUE))),atol=1e-12)
})
save_comparison(do.call(rbind,tests),"verification/external/56g.tsv")
