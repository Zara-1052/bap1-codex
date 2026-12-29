# verification/chromatin/check_28fg.R
# All identifiers, integer and rank choices exact. Use the 28e bound
# for full-precision effects and require original four-decimal summaries.
# Working directory: research/R
# Rscript verification/chromatin/check_28fg.R
source("verification/chromatin/compare_printed.R")
base <- "28_specificity/tables"
ref <- "../investigations/ub_composition/specific/results"
for (version in c("local","global")) {
  historical <- if(version=="local") ref else file.path(ref,"archive_run3_global_only")
  for (name in c("diffbind_insample_excess","diffbind_heldout_sized")) {
    earlier <- fread(file.path(historical,paste0(name,".tsv")),dec=".",na.strings=c("NA",""))
    fresh <- fread(file.path(base,version,"effects",paste0(name,".tsv")),dec=".",na.strings=c("NA",""))
    keys <- if(name=="diffbind_heldout_sized") c("tmin","ref","null","sel","held","direction","rank") else c("ref","set","date")
    discrete <- grep("^n($|_)",names(fresh),value=TRUE)
    values <- setdiff(names(earlier)[vapply(earlier,is.numeric,TRUE)],c(keys,discrete))
    signed <- grep("excess",values,value=TRUE)
    compare_tables(paste0("28_",version,"_",name),fresh,earlier,keys,values,1e-11,1e-13,
                   thresholds=setNames(rep(list(0),length(signed)),signed))
  }
}
assertions <- list(tails=c("universe","subset","tmin","cre","ref","rank","tail","direction"),
       band=c("universe","subset","tmin","cre","band","ref","direction"),
       crosspair=c("universe","subset","tmin","cre","ref","null","weighting"),
       density=c("universe","subset","ref","set","decile"),
       diffbind_heldout=c("tmin","ref","rank","direction","null"),
       diffbind_insample=c("ref","set","n"))
for (name in names(assertions)) {
  file <- paste0(name,"_summary.tsv")
  original <- fread(file.path(ref,"summary",file),na.strings=c("","NA"))
  fresh <- fread(file.path(base,"local/summary",file),na.strings=c("","NA"))
  compare_printed(paste0("28_summary_",name),fresh,original,assertions[[name]],"%.4f",
        exact=c("held_dates_beyond_quiet_of_12"))
}
