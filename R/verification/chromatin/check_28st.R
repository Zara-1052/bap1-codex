# verification/chromatin/check_28st.R
# Exact bins, membership, coordinates and call sets. Use 1e-12
# absolute + 1e-13 relative for logarithms, coverage slopes, Gini
# and distribution functions. Compare matrices at printed precision.
# Working directory: research/R
# Rscript verification/chromatin/check_28st.R

source("verification/chromatin/compare_tables.R")
root <- "28_spike/tables"
archive <- "../investigations/ub_composition/spike/results"
for (release in c("pilot","expansion")) {
  actual <- file.path(root,"coverage",release)
  original <- if (release=="pilot") archive else file.path(archive,release)
  labels <- list(ecoli_bins_10kb_unique="bin",ecoli_uniformity=c("library","masked"),ecoli_genotype_bins="bin")
  if (release=="pilot") labels$ecoli_low_bins <- "start"
  for (key in names(labels)) {
    filename <- paste0(key,".tsv")
    x <- fread(file.path(actual,filename),na.strings="NA")
    y <- fread(file.path(original,filename),na.strings="NA")
    numeric <- intersect(c("mean","median","max_over_median","gini","gini_poisson_expected","gini_poisson_sd",
         "ori_ter_ratio_fit","ori_ter_r","log2_mut_ctrl_vs_global","p","q"),names(x))
    compare_tables(paste0("28_",release,"_",key),x,y,labels[[key]],numeric,1e-12,1e-13,
                   thresholds=list(q=.05,log2_mut_ctrl_vs_global=0))
  }
  for (filename in c("ecoli_hotspots.tsv","ecoli_zero_runs_pooled.tsv")) {
    stopifnot(!nrow(fread(file.path(actual,filename))),all(readLines(file.path(original,filename))==""))
  }
  cat(release,"empty pooled zero-run and hotspot sets confirmed\n")
}
new <- file.path(root,"sharing")
previous <- file.path(archive,"expansion/sharing")
get <- function(path) fread(path,na.strings=c("","NA"))
for (sheet in c("duplicate_sharing","extra_diagnostics","ecoli_share_pairs","ecoli_distinct_fragments",
                 "ecoli_pool_size_lincoln_petersen")) {
  filename <- paste0(sheet,".tsv")
  x <- get(file.path(new,filename))
  y <- get(file.path(if(startsWith(sheet,"ecoli"))previous else archive,filename))
  id <- if("library" %in% names(x)) "library" else c("a","b")
  fields <- names(y)
  numeric <- intersect(c("ecoli_dup_fraction","frac_unique_shared","frac_shared_if_shifted_7bp",
                     "mouse_sub_dup_fraction","share","shift7","N_hat"),fields)
  compare_tables(paste0("28_",sheet),x[,..fields],y,id,numeric,1e-12,1e-13)
}
precision <- c(ecoli_share_matrix=4L,ecoli_share_matrix_shift7=5L,ecoli_bin_profile_correlation=3L)
for (sheet in names(precision)) {
  filename <- paste0(sheet,".tsv")
  x <- get(file.path(new,filename))
  y <- get(file.path(if (sheet=="ecoli_bin_profile_correlation") archive else previous,filename))
  setnames(y,1L,"library")
  fields <- setdiff(names(x),"library")
  x[,(fields):=lapply(.SD,round,digits=precision[[sheet]]),.SDcols=fields]
  compare_tables(paste0("28_",sheet),x,y,"library")
}
