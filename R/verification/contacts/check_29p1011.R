# Pair membership, exclusions, within-library contrasts, transformed
# controls, allocation ranks and chromosome jackknife intervals.
source("verification/contacts/partner_results.R")
checks <- list()
for (group in scopes) {
  sites <- outcome_files(paste0("sites_",group))
  fields <- names(sites$b)
  single <- fields[match("sum_c",fields):match("e_ac_d",fields)]
  for (field in single) sites$b[[field]] <- float32(sites$b[[field]])
  checks[[paste(group,"sites")]] <- check_columns(sites$a,sites$b,paste(group,"partners printed"),
      tolerance=1e-11,exact=setdiff(fields,c("accessibility","priority","pc_c","pc_d","e_pc_c","e_pc_d","ncg_frac")))
  pairs <- outcome_files(paste0("selected_",group))
  checks[[paste(group,"selected")]] <- check_columns(pairs$a,pairs$b,paste(group,"assigned choices"))
  features <- outcome_files(paste0("checks_",group))
  checks[[paste(group,"checks")]] <- check_columns(features$a,features$b,paste(group,"feature contrasts"),
        exact=c("n","nhigh","nlow","nchrom","valid","high_gt","low_gt"),tolerance=5e-12,relative=1e-13)
  library <- outcome_files(paste0("library_",group))
  checks[[paste(group,"library")]] <- check_columns(library$a,library$b,paste(group,"individual scores"),
        exact=c("n","nhigh","nlow","nchrom"),tolerance=5e-12,relative=1e-13)
  checks[[group]] <- compare_effects(paste0("pairs_",group),c("panel","score","method","readout"))
}
write_comparisons(checks,"29p1011.tsv")
