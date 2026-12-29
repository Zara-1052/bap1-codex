# Rscript verification/external/check_87ik.R
# Exact overlap of all tests, fitted rows, date assignments and
# validity masks. See activity_compare.R for predeclared tolerances.
# Eigenvectors represent a direction up to a single sign per matrix.
source("verification/external/activity_compare.R")
source("87_activity_precision/atac_variation.R")
tests <- compare_projections("bands")
key <- c("model","method","target","term")
tests <- c(tests,check_associations("activity_bands",c(key,"omit"),file="activity_bands.tsv.gz"),
       check_associations("activity_bands_summary",key),
       check_associations("activity_atac",c("model","term")),
       check_associations("activity_path",c("model","frac","target")))
# A sign convention is not an eigenvector difference. For each
# matrix choose the same orientation before comparing components.
x <- activity_result("activity_failure.tsv")
y <- capture("activity_failure")
ids <- c("model","method","key")
stopifnot(all(x[ids]==y[ids]))
signs <- dplyr::bind_rows(lapply(split(seq_len(nrow(x)),paste(x$model,x$method)),function(i) {
  dp <- sum(x$component[i]*y$component[i])
  stopifnot(abs(abs(dp)-1)<1e-8)
  data.frame(x[i[1],c("model","method")],orientation=sign(dp),dot=dp)
}))
j <- match(paste(x$model,x$method),paste(signs$model,signs$method))
x$component <- x$component*signs$orientation[j]
fields <- c("min_eigen","component","without_key")
tests$direction <- compare_tables(x,y,"smallest eigendirection",ids,fields,1e-8,1e-9)
tests$text <- compare_tables(x,file.path(original,"activity_failure.tsv"),"printed eigendirection",ids,fields,1e-8,1e-9)
write_precise(signs,"verification/external/87ik_directions.tsv")
print(table(signs$orientation))

# Recover the initial width failure. Returning only the first two
# columns made ATAC sample 9 unavailable (zero-based index 8).
grid <- read_activity("grid")
old <- neighborhood(grid$atac,grid$sites)$values[,1:2]
width_error <- tryCatch(old[,9],error=conditionMessage)
peaks <- read_activity("peaks")
x <- peaks$sites[setdiff(names(peaks$sites),"row")]
row_error <- tryCatch(x[,"row"],error=conditionMessage)
stopifnot(is.character(width_error),is.character(row_error))
cat(width_error,row_error,"\n")
new <- activity_result("activity_bands.tsv.gz")
for (stage in c("width","missing")) {
  old <- capture(paste0(stage,"_before_error"))
  run <- new[new$model %in% old$model, ]
  stopifnot(nrow(old)==if (stage=="width") 5760L else 21120L)
  real <- setdiff(names(run),c(key,"omit","n","valid"))
  tests[[stage]] <- compare_tables(run,old,paste(stage,"prior successes"),c(key,"omit"),real,1e-8,1e-9)
}
common <- activity_result("shared_estimates.tsv")
stopifnot(nrow(common)==6000L,all(common$valid==common$initial),max(abs(common$change),na.rm=TRUE)<1e-7)
save_comparison(do.call(rbind,tests),"verification/external/87ik.tsv")
