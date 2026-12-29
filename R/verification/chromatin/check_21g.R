# Rscript verification/chromatin/check_21g.R from research/R
# Exact role combinations, locus counts, non-estimability flags and missing
# cells. Allow 5e-7 absolute in log and percentage-point effects and 1e-8
# relative on ESS for the logistic score tolerances and float32 storage.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations/variant/results"
keys <- c("mark","format","band","training","baseline","held","adjust","dna_test","outcome")
for (k in c("z","ub","ac","atac","z_pilot")) {
  f <- if (k == "z_pilot") "z_held_pilot.tsv.gz" else paste0(k,"_held.tsv.gz")
  path <- if (k == "z_pilot") file.path(out,"historical") else out
  x <- fread(file.path(path,f))
  fields <- setdiff(names(x),c(keys,"n","supported"))
  compare_tables(paste0("21g_",k),x,file.path(ref,f),keys,fields,atol=5e-7,rtol=1e-8,
                 thresholds=list(observed=0,chr025=0,chr975=0,ess=500,max_imbalance=.005))
  print(x[, .(fits=.N/4, unsupported=sum(!supported)/4),by=.(mark,band,adjust)])
}
