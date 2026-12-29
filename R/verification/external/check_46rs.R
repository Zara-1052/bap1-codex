# Rscript verification/external/check_46rs.R
# Chromosome refits use the same optimizer as the full-data fits.
# Allow 5.1e-10 relative for ten-digit outputs plus 2e-10 in the last
# subtraction. Check every direction and interval classification exactly.
source("verification/core/compare.R")
source("shared/precision.R")
ref <- "../investigations/ring_dna/results"
tables <- "46_ring_dna/tables"
data.table::setDTthreads(1L)
key <- c("panel","comparison","model")
keys <- list(refit_chromosomes=c(key,"select","evaluate","omitted"),
             weights_omissions=c(key,"select","evaluate","outcome"),
             paired_weights=c(key,"outcome"))
ev <- list()
for (tag in names(keys)) {
  path <- paste0(tag,".tsv.gz")
  rpath <- if (tag=="paired_weights") "paired_weights_10digits.tsv.gz" else path
  x <- read_tsv(file.path(tables,rpath))
  y <- read_tsv(file.path(ref,path))
  stopifnot(!anyDuplicated(x[keys[[tag]]]),!anyDuplicated(y[keys[[tag]]]))
  exact <- c(keys[[tag]],"balance","n1","n0","status","n_cov","optimizer_ok","n_subfits_flagged")
  fields <- setdiff(names(y),exact)
  directions <- switch(tag,refit_chromosomes=setdiff(fields,"min_ess"),
                       paired_weights=c("B1","B2","estimate","lo","hi"),
                       weights_omissions=c("difference","chr_lo","chr_hi"))
  for (field in directions) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],fields,atol=2e-10,rtol=5.1e-10)
}
exact <- read_tsv(file.path(tables,"paired_weights.tsv.gz"))
released <- read_tsv(file.path(tables,"paired_weights_10digits.tsv.gz"))
stopifnot(identical(exact[keys$paired_weights],released[keys$paired_weights]))
rounding <- do.call(rbind,lapply(directions,function(k) {
  a <- exact[[k]]
  b <- released[[k]]
  i <- which.max(abs(a-b))
  data.frame(field=k,n=length(a),sign_changes=sum(sign(a)!=sign(b)),max_delta=max(abs(a-b)),
             exact[i,keys$paired_weights],unrounded=a[i],after_text=b[i])
}))
write_precise(rounding,"verification/external/46s_text_effect.tsv")
print(rounding)
old <- read_tsv("46_ring_dna/historical/initial_solver.tsv")
last <- tail(old,1)
log <- readLines("../logs/ring_balance_sets.log")
stopifnot(!last$success,last$iterations==1500,grepl("REACHED LIMIT",last$reason),
          any(grepl("REACHED LIMIT', 1500",log,fixed=TRUE)))
save_comparison(do.call(rbind,ev),"verification/external/46rs.tsv")
