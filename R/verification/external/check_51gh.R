# Rscript verification/external/check_51gh.R
# Integer scores and tied memberships are exact. Per-region reductions
# must agree within 1e-10 points. Require equality of all sign and tie
# decisions at 1e-8, the historical cutoffs. Exports differ in precision
# (10 to 13 significant digits). Allow one final displayed step.
source("shared/formats.R")
source("verification/core/compare.R")
source("51_dyads/rank_sites.R")
ref <- "../investigations/dyads/results"
tables <- "51_dyads/tables"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/dyads")
results <- list()
a <- read_tsv(file.path(tables,"rank_inputs.tsv"))
b <- read_tsv(file.path(ref,"rank_inputs.tsv"))
results$inputs <- compare_tables(a[-2],b[-2],"rank_inputs")
data.table::setDTthreads(2L)
for (i in seq_len(nrow(a))) {
  chr <- a$chrom[i]
  old <- file.path(packed,paste0(chr,"_heldout.parquet"))
  new <- file.path("51_dyads/ranking",paste0(chr,".rds"))
  stopifnot(digest::digest(file=old,algo="sha256")==b$sha256[i],
            digest::digest(file=new,algo="sha256")==a$sha256[i])
  x <- readRDS(new)
  y <- read_parquet(old)
  stopifnot(nrow(x)==a$n[i],nrow(y)==b$n[i])
  fields <- grep("^(train$|within_|M|H)",names(y),value=TRUE)
  results[[chr]] <- compare_tables(x,y,chr,numeric_fields=fields,atol=1e-10)
  status <- function(x) data.frame(posM=x$M>1e-8,posH=x$H>1e-8,negM=x$M< -1e-8,
                                   negH=x$H< -1e-8,tied=x$train<1e-8)
  results[[paste(chr,"calls")]] <- compare_tables(status(x),status(y),paste0(chr,"_calls"))
}
for (tag in c("rank_by_chr","rank_summary","baseline_by_chr","baseline_summary")) {
  file <- paste0(tag,".tsv",if (endsWith(tag,"_chr")) ".gz" else "")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  key <- intersect(c("panel","window","chrom","sort","train_batch","weighting","low","high","pair1","pair2"),names(y))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  exact <- c(key,"n","sites","posM","posH","negM","negH","tied","occurrences")
  digits <- switch(tag,rank_by_chr=11,baseline_by_chr=13,10)
  results[[tag]] <- compare_tables(x,y,tag,key,setdiff(names(x),exact),atol=1e-10,rtol=10^(1-digits))
}
# Reproduce the 1,500 tie challenges using the source RNG. Independently
# count lesser and greater values at each site, including a full tie.
np <- reticulate::import("numpy",convert=FALSE)
generator <- np$random$default_rng(115L)
direct <- function(x) {
  t <- length(x)/4
  vapply(x,function(z) {
    same <- sum(x==z)
    top <- max(0,min(t-sum(x>z),same))
    low <- max(0,min(t-sum(x<z),same))
    (top-low)/(same*t)
  },0)
}
for (k in c(1L,2L,3L,10L,1000L)) {
  n <- as.integer(array_from_file(generator$integers(4L,80L,300L)))
  region <- rep(seq_along(n),n)
  scores <- as.numeric(array_from_file(generator$integers(0L,k,length(region))))
  weights <- quarter_weights(region,scores,n)
  expected <- unlist(lapply(split(scores,region),direct),use.names=FALSE)
  stopifnot(max(abs(weights-expected))<=1e-10)
  cat(k,length(n),"tie probes passed\n")
}
save_comparison(do.call(rbind,results),"verification/external/51gh.tsv")
