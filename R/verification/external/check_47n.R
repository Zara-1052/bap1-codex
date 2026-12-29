# Rscript verification/external/check_47n.R
# The archived scoring table was unrounded. Use 1e-10 for floating
# point centering and Cholesky solves. Check every unrounded prediction
# and each assignment through a read-only rerun of the original method.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
score <- "switch_forecast.tsv"
checks <- list(scores=compare_tables(file.path(tables,score),file.path(ref,score),
                    "forecast",numeric_fields=c("q2","rho","auc"),atol=1e-10))
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"),JOBLIB_MULTIPROCESSING="0")
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath("../investigations/progression"))
# Capture the prediction matrix the historical code supplied to its
# scorer, along with gene IDs, without changing any source on disk.
original <- reticulate::py_run_string("
import switching as s
import sys
s.write=lambda *a,**kw:None
g=s.build()
collect={}
def capture(frame,event,arg):
    if event=='call' and frame.f_code is s.r2_score.__code__:
        loc=frame.f_back.f_locals
        if loc.get('j')==0:
            key=loc['label']+' '+loc['name']
            collect[key]=(loc['q'].id.to_list(),loc['pred'].copy())
sys.setprofile(capture)
try:
    s.backup(g)
finally:
    sys.setprofile(None)
",local=FALSE,convert=FALSE)
actual <- readRDS(file.path(tables,"forecast.rds"))
reference <- reticulate::py_to_r(original$collect)
stopifnot(setequal(names(reference),names(actual)))
for (name in names(reference)) {
  pred <- actual[[name]]$pred
  id <- unlist(reference[[name]][[1]],use.names=FALSE)
  stopifnot(identical(rownames(pred),id))
  z <- reference[[name]][[2]]
  colnames(z) <- colnames(pred)
  checks[[name]] <- compare_tables(as.data.frame(pred),as.data.frame(z),name,
                          numeric_fields=colnames(pred),atol=1e-10)
}
save_comparison(do.call(rbind,checks),"verification/external/47n.tsv")
