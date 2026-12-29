# verification/chromatin/replay_28_failures.R
# Reproduce only the two failing Python operations in the old logs.
# The failed files were replaced. The inputs use 28a–d measurements,
# never outputs from the reference analysis.
# Working directory: research/R
# Rscript verification/chromatin/replay_28_failures.R

library(data.table)
setDTthreads(1L)
source("28_specificity/relative_signal.R")
source("shared/precision.R")
path <- "28_specificity/tables"
logs <- "../investigations/ub_composition/specific/logs"
# Preserve the class text independently of changes to reticulate's
# traceback formatting and the path of the isolated R installation.
error_message <- function(expr) {
  tryCatch({force(expr)
    stop("Historical operation no longer fails")},python.builtin.TypeError=function(e) {
    strsplit(conditionMessage(e),"\n",fixed=TRUE)[[1L]][1L]
  })
}
# Run 1 supplied an array of floating-point totals. The count values
# are integral but the random-number routine requires integer storage.
dates <- readRDS(file.path(path,"pools/float32_dates.rds"))
u <- readRDS(file.path(path,"float32/null/me3_peaks.rds"))
pools <- date_matrices(u,dates)
n <- pools$mut+pools$ctrl
storage.mode(n) <- "double"
stopifnot(all(n==round(n)))
odds <- dates$N_mut*2^dates$q01_shift
probability <- odds/(odds+dates$N_ctrl)
rng <- np$random$default_rng(5000L)
p <- np$broadcast_to(np$array(probability),as.integer(dim(n)))
run1 <- error_message(rng$binomial(n,p))
alternative <- rng$binomial(np$array(n,dtype="int64"),p)
stopifnot(identical(dim(n),dim(reticulate::py_to_r(alternative))))

# Run 4 applied .items() before the dictionary union. The dictionary
# view tried to hash a DataFrame. Use actual eligible peak/window tables
# from the reconstructed release to verify both orders.
peak <- readRDS(file.path(path,"local/null/me3_peaks.rds"))[!cre & T>=10]
quiet <- readRDS(file.path(path,"local/null/me3_q01_primary.rds"))[T>=10]
scope <- reticulate::import_main(convert=FALSE)
scope$observed <- reticulate::r_to_py(as.data.frame(peak))
scope$quiet <- reticulate::r_to_py(as.data.frame(quiet))
reticulate::py_run_string(paste("import numpy as np","nulls = {'primary': (quiet, np.ones(len(quiet)))}",sep="\n"))
run4 <- error_message(reticulate::py_eval("{'peaks': (observed, np.ones(len(observed)))} | nulls.items()"))
alternative <- reticulate::py_eval("len(({'peaks': (observed, np.ones(len(observed)))} | nulls).items())")
stopifnot(alternative==2L)
evidence <- data.table(release=c(1L,4L),observed=c(run1,run4))
evidence[,expected:=vapply(release,function(i)
   grep("^TypeError:",readLines(file.path(logs,paste0("specific_run",i,".log"))),value=TRUE),character(1L))]
evidence[,matched:=observed==expected]
print(evidence)
write_precise(evidence,"verification/chromatin/28_historical_failures.tsv")
stopifnot(all(evidence$matched))
