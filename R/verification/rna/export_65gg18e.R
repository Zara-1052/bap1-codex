# From research/R in mariner_env   Rscript verification/rna/export_65gg18e.R
# Keep the independently regenerated designs for the solver cross-check.
source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
inputs <- query_genes("predictor_fits.rds")
out <- "verification/rna/iterations/gst/solver_guard"
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Use a fresh solver comparison directory")
for (name in names(change_h)) {
  d <- inputs[[name]]$audit
  design <- data.frame(gene=d$gene,positive=d$target,native_score=d$linear,d$design)
  write_precise(design,file.path(out,paste0(name,".tsv.gz")))
  cat(name,nrow(design),"genes and",ncol(d$design),"predictors including intercept\n")
}
