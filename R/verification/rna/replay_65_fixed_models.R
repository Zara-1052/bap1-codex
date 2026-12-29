# Rscript verification/rna/replay_65_fixed_models.R (mariner_env)
# Same count matrix as archived, but intercept all estimates before export.
root <- "verification/rna/iterations/65_fixed"
original <- "../reviews/final/histone"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
work <- file.path(root,"edge")
stopifnot(!dir.exists(work))
dir.create(work)
stopifnot(all(file.copy(file.path(original,c("counts.tsv.gz","libraries.tsv")),work)))
program <- readLines(file.path(original,"fits.R"))
program[startsWith(program,"folder <-")] <- "folder <- destination"
stopifnot(!any(grepl("Sys.getenv",program)))
env <- new.env(parent=globalenv())
env$destination <- work
env$glmQLFTest <- function(fit,...) {
  tab <- edgeR::glmQLFTest(fit,...)
  out <- file.path(work,paste0(env$region_name,"_",env$norm,".rds"))
  saveRDS(list(design=env$design,y=env$m,keep=env$keep,samples=env$d$samples,
     dispersion=env$d$tagwise.dispersion,common=env$d$common.dispersion,coefficients=fit$coefficients,
     statistics=tab$table),out)
  cat("Captured unrounded model in",out,"\n")
  tab
}
eval(parse(text=program),envir=env)
