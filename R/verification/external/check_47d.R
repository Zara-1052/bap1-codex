# Rscript verification/external/check_47d.R
# Run only the read-only original functions of data.py. R independently
# constructs all inputs in 47d. No eligibility field or rate is rounded.
source("verification/core/compare.R")
source("shared/formats.R")
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
src <- reticulate::import_from_path("data",path=normalizePath("../investigations/progression"),convert=FALSE)
list_python <- reticulate::import_builtins(convert=FALSE)$list
pools <- read_tsv("47_progression/tables/pools.tsv")
samples <- reticulate::py_to_r(src$META)
checks <- list(pools=compare_tables(pools,samples[names(pools)],"pools"))
for (panel in c("genes","grid","long","ac","atac","ub","me3","ring")) {
  fresh <- readRDS(file.path("47_progression/measurements",paste0(panel,".rds")))
  ref <- src$inputs(panel)
  x <- reticulate::py_to_r(ref[[0L]])
  # The peak source imports clean but leaves cre in the full panel.
  if ("source_row" %in% names(x))
    x$cre <- reticulate::py_to_r(src$fetch(panel,"near",columns=list("cre")))$cre
  selected <- reticulate::py_to_r(list_python(src$populations(panel,ref[[0L]])))
  masks <- as.data.frame(setNames(lapply(selected,function(a) as.vector(a[[2]])),
                                  vapply(selected,"[[","",1L)))
  m <- array_from_file(ref[[1L]])
  masks$share_ok <- rowSums(m[,,1]+m[,,2]>=20,na.rm=TRUE)==16
  h <- fresh$populations
  h$share_ok <- fresh$share_ok
  checks[[panel]] <- compare_tables(cbind(fresh$regions,h),cbind(x[names(fresh$regions)],masks),panel)
  for (j in 1:2) {
    name <- c("mc","hmc")[j]
    v <- fresh[[name]]
    y <- m[,,j]
    colnames(y) <- samples$sample_id
    tag <- paste(panel,name,sep="_")
    checks[[tag]] <- compare_tables(as.data.frame(v),as.data.frame(y),tag)
  }
}
save_comparison(do.call(rbind,checks),"verification/external/47d.tsv")
