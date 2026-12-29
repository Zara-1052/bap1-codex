# Match every forecast against the source StandardScaler and Cholesky
# ridge, including all five held-out chromosomes fitted within holdout.
# Allow 1e-9 absolute plus 1e-10 relative for R matrix solves. Require
# identical memberships and SST after float32 decoding, and compare
# rank correlations directly. No change in sign of Q2, rho or gains.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "29_contacts/tables"
prior <- "../investigations/polycomb/results"
reticulate::source_python("verification/contacts/replay_29n.py")
folder <- private_neighbors(normalizePath(".."),Sys.getenv("BAP1_WORK","/data2/codex/work"),
                             Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
checks <- list()
for (group in c("training","holdout","all")) {
  source <- chromosome_predictions(group,folder)
  for (method in names(source)) {
    entry <- source[[method]]
    file <- file.path(out,"forecasts",paste0(group,"_",method,".rds"))
    fresh <- readRDS(file)
    name <- paste(group,method)
    checks[[name]] <- check_columns(fresh$rows,entry$rows,paste(name,"records"))
    stopifnot(identical(names(fresh$values),names(entry$values)))
    for (fit in names(fresh$values)) {
      fields <- entry$predictors[[fit]]
      values <- fresh$values[[fit]]
      stopifnot(identical(colnames(values),names(fields)),identical(colnames(values),names(entry$values[[fit]])))
      for (setting in names(fields)) stopifnot(identical(unname(unlist(fields[[setting]])),
                                                          unname(fresh$predictors[[fit]][[setting]])))
      tag <- paste(name,fit)
      checks[[tag]] <- check_columns(values,entry$values[[fit]],tag,tolerance=1e-9,relative=1e-10)
    }
  }
  file <- paste0("contact_models_",group,".tsv")
  a <- fread(file.path(out,file))
  b <- fread(file.path(prior,file))
  checks[[paste(group,"summary")]] <- check_columns(a,b,paste(group,"forecast quality"),exact=c("fold","n"),
                                                  tolerance=1e-10)
  for (x in list(a,b)) x[,gain:=q2-q2[model=="linear"],by=.(method,fold,adjust,partner)]
  stopifnot(identical(sign(a$q2),sign(b$q2)),identical(sign(a$rho),sign(b$rho)),
            identical(sign(a$gain),sign(b$gain)))
  file <- paste0("contact_models_chrom_",group,".tsv.gz")
  a <- fread(file.path(out,file))
  b <- fread(file.path(prior,file))
  b[,sst:=float32(sst)]
  checks[[paste(group,"components")]] <- check_columns(a,b,paste(group,"chromosome errors"),exact=c("fold","n","sst"),
                                                      tolerance=1e-9,relative=1e-10)
}
write_comparisons(checks,"29n06.tsv")
