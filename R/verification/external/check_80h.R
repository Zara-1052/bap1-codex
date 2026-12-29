# Rscript verification/external/check_80h.R
# Allow 1e-8 in individual predictions (different centered products
# and matrix solvers, below the original standardized check of 2e-6).
# Verify every chromosome's model membership and prediction. Refit
# the original model from the read-only large regional input, keeping
# only the largest differences to avoid two duplicate prediction sets.
source("verification/external/region_checks.R")
source("80_discordance/regional_ridge.R")
Sys.setenv(JOBLIB_MULTIPROCESSING="0",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
data.table::setDTthreads(1L)
file <- local_object("../investigations/discordance/results/regional.parquet")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
jobs <- list.files("80_discordance/ridge",pattern="[.]rds$",full.names=TRUE)
stopifnot(length(jobs)==20L)
evaluate <- function(path) {
  replay <- reticulate::import_from_path("region_source",path="verification/external",convert=FALSE)
  replay$load_original(file)
  tag <- sub("[.]rds$","",basename(path))
  mode <- sub("_.*$","",tag)
  cohort <- sub("_(main|CAC)$","",sub("^[^_]+_","",tag))
  extra <- endsWith(tag,"_CAC")
  set <- prediction_sets(mode,cohort,"linear",extra)
  z <- region_cohort(model_input(),cohort,set$fields,set$outcomes)
  A <- as.matrix(z[set$fields])
  stored <- readRDS(path)
  original <- reticulate::py_to_r(replay$predict_linear(cohort,mode,extra))
  stopifnot(setequal(names(original),names(set$models)),identical(names(stored),autosomes))
  report <- list()
  for (chr in autosomes) {
    test <- z$chrom==chr
    parameters <- stored[[chr]]
    stopifnot(identical(names(parameters$xm),colnames(A)),parameters$n==sum(!test))
    predicted <- predict_centers(A[test, ,drop=FALSE],parameters)
    for (name in names(original)) {
      a <- predicted[[name]]
      b <- original[[name]][test, ,drop=FALSE]
      stopifnot(identical(dim(a),dim(b)),identical(colnames(a),set$outcomes))
      err <- abs(a-b)
      loc <- apply(err,2,which.max)
      report[[paste(chr,name)]] <- data.frame(model=tag,subset=name,chrom=chr,
               outcome=set$outcomes,bins=nrow(a),changed=colSums(a!=b),failed=colSums(err>1e-8),
               signs=colSums(sign(a)!=sign(b)),max_abs=apply(err,2,max),
               start=z$start[test][loc],row.names=NULL)
    }
  }
  cat(tag,"verified",length(original),"models\n")
  do.call(rbind,report)
}
parts <- parallel::mclapply(jobs,evaluate,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(jobs[bad[1]]," ",parts[[bad[1]]])
results <- do.call(rbind,parts)
write_precise(results,"verification/external/80h_predictions.tsv.gz")
print(head(results[order(-results$max_abs), ]))
cat(sum(results$bins),"predictions,",sum(results$failed),"failures and",sum(results$signs),"signs changed\n")
check_scores("linear","80h")
stopifnot(!any(results$failed>0L),!any(results$signs>0L))
