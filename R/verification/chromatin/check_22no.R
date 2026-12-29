# Rscript verification/chromatin/check_22no.R from research/R.
# Exact base and fragment counts and keys. Allow 5e-12 absolute on log
# ratios, class shares and differences from the earlier implementation.
source("verification/chromatin/compare_tables.R")
out <- "22_ubiquitin/tables/geometry"
ref <- "../investigations/ub_composition/verify"
fields <- list(set_bp="set",class_bp="class",variant_class_bp="class",
               variant_library_shares=c("srr","variant"),variant_date_effects=c("variant","date"),
               date_effects="class",contrasts="contrast",comparison_class_bp="class",
               comparison_library_shares="variant",comparison_date_effects=c("variant","group"))
for (name in names(fields)) {
  f <- paste0(name,".tsv")
  fresh <- fread(file.path(out,f),na.strings=c("NA",""))
  original <- fread(file.path(ref,f),na.strings=c("NA",""),integer64="double")
  if (name %in% c("set_bp","comparison_class_bp","variant_class_bp")) setnames(original,1L,fields[[name]])
  continuous <- switch(name, set_bp=character(),class_bp="fraction_of_readable",
      variant_class_bp=character(),comparison_class_bp=character(),
      variant_library_shares=grep("^share_",names(original),value=TRUE),
      comparison_library_shares=grep("log2",names(original),value=TRUE),
      setdiff(names(original),c(fields[[name]],"n_dates_positive")))
  compare_tables(paste0("22n_",name),fresh,original,fields[[name]],continuous,5e-12)
}
original <- fread(file.path(ref,"library_shares.tsv"))
fresh <- fread(file.path(out,"variant_library_shares.tsv"))[variant=="exact"]
compare_tables("22n_exact",fresh[,names(original),with=FALSE],original,"srr",
               grep("^share_",names(original),value=TRUE),5e-12)
