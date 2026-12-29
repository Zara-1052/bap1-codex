# Rscript verification/chromatin/check_25opq.R
# Printed model tables require agreement at the archived rounding.
# Verify signs, degrees of freedom and the residual models separately.
source("verification/chromatin/compare_printed.R")
d <- "../reviews/opus_audit/code_delegates_2/results"
v <- "../reviews/opus_audit/code_delegates_2/verify/results"
a <- "../investigations/ub_composition/results"
path <- "25_assays/tables/uncertainty"
read <- function(name) fread(file.path(path,paste0(name,".tsv")),na.strings=c("NA",""))
compare_printed("25o_all",read("library_level_all")[subset!="260810 only"],
  file.path(d,"library_level_all.tsv"),c("assay","quantity","subset"),"%.4f",
  c("estimate","se","lo","hi"))
compare_printed("25o_contrast",read("library_level_contrast"),file.path(d,"library_level_contrast.tsv"),
  c("subset","contrast"),"%.5g",c("estimate","se","lo","hi","resid_sd"))
compare_printed("25o_intervals",read("intervals"),file.path(v,"v1_intervals.tsv"),
  c("source","subset","quantity","model"),"%.5g")
compare_printed("25o_homogeneity",read("date_homogeneity"),file.path(v,"v4_date_homogeneity.tsv"),
  c("F_df","pure_error_df"),"%.5g")
compare_printed("25o_pairings",read("domain_pairings"),file.path(v,"v1_me3_pairings.tsv"),
  "pairing","%.5g","mean")
archive <- fread(file.path(d,"four_date_intervals.tsv"))
compare_printed("25p_units",read("date_intervals"),archive[startsWith(quantity,"shares")],
  "quantity","%.5g",exact=c("n","signflip_p","signflip_floor"))
models <- readRDS(file.path(path,"models.rds"))
for (fit in models) {
  X <- fit$design
  stopifnot(identical(colnames(X)[ncol(X)],"mut"),all(X[,1]==1L),all(X[,"mut"] %in% c(0,1)))
  b <- solve(crossprod(X),crossprod(X,fit$response))
  stopifnot(length(fit$response)-qr(X)$rank==fit$summary$df,abs(tail(b,1L)-fit$summary$estimate)<1e-11)
}
flips <- readRDS(file.path(path,"assignments.rds"))
for (run in flips) {
  stopifnot(nrow(unique(run$signs))==2^length(run$values),
           all(abs(rowMeans(sweep(run$signs,2L,run$values,"*"))-run$means)<1e-15))
}
cat(length(models),"fitted designs and every sign assignment checked\n")
selection <- "25_assays/tables/selection"
for (k in c("me3_selection_counts","me3_selection_check")) {
  name <- paste0(k,".tsv")
  counts <- endsWith(k,"counts")
  key <- if(counts)"name" else c("date","set")
  compare_tables(paste0("25q_",k),file.path(selection,name),file.path(a,name),key,
      if(counts) character() else c("domain","quiet","domain_minus_quiet"),1e-11,
      thresholds=list(domain_minus_quiet=0))
}
