# Rscript verification/rna/check_94c09.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
root <- file.path(earlier,"models_checked")
meta <- read_ref("designs.tsv",root)
coefficients <- read_summary("width_adjusted.tsv")
fits <- readRDS(file.path(table_dir,"width_models.rds"))
keys <- c("label","geometry","tss","outcome","model","term")
reference <- read_ref("width_adjusted.tsv")
checks <- list(table=check_chip("width-model coefficients",coefficients,reference,keys,tol=1e-8,
                               signs=c("logOR","lo","hi")))
stopifnot(nrow(meta)==length(fits),all(meta$converged))
items <- list()
for (k in seq_len(nrow(meta))) {
  run <- meta[k,]
  adjusted <- as.integer(grepl("lw",run$model,fixed=TRUE))
  id <- paste(run$label,run$geometry,run$tss,run$outcome,adjusted,sep="/")
  fit <- fits[[id]]
  ref <- read_npz(file.path(root,"design",paste0(run$index,".npz")))
  stopifnot(fit$converged,length(fit$uid)==run$rows)
  items[[paste(id,"steps")]] <- part4(paste(id,"steps"),fit$iterations,run$iterations)
  for (field in names(ref)) {
    name <- paste(id,field)
    tol <- if (field %in% c("uid","chrom","y")) 0 else if (field=="x") 1e-12 else 1e-8
    items[[name]] <- part4(name,fit[[field]],ref[[field]],tol=tol,sign_test=field=="beta")
  }
}
finish_chip(checks,"09")
chip_arrays(items,"09_fits")
