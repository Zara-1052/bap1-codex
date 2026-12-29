# verification/chromatin/check_28e.R
# Exact strata, group sizes, splits, support, tail and classification
# counts. Use 1e-11 absolute plus 1e-13 relative for differences in
# weighted reductions. Check all effect and interval signs explicitly.
# Working directory: research/R
# Rscript verification/chromatin/check_28e.R
source("verification/chromatin/compare_tables.R")
root <- "28_specificity/tables"
old <- "../investigations/ub_composition/specific/results"
key <- c("universe","subset","tmin","cre")
data <- list(filters=key,heldout_tails=c(key,"ref","null","weighting","rank","sel","held","tail","direction"),
             crosspair_cov=c(key,"ref","null","weighting","pairA","pairB"),
             band_calls=c(key,"ref","sel","held","direction"),
             density_strata=c("universe","subset","tmin","ref","set","decile","sel"))
for (version in c("global","local")) {
  archive <- if (version=="global") file.path(old,"archive_run3_global_only") else old
  for (table in names(data)) {
    if (table=="density_strata" && version=="global") next
    suffix <- if (table=="filters") ".tsv" else ".tsv.gz"
    path <- file.path(archive,paste0(table,suffix))
    if (!file.exists(path)) path <- sub("[.]gz$","",path)
    historical <- fread(path,dec=".",na.strings=c("","NA"),colClasses=list(character=
      if (table=="heldout_tails") c("held_date1","held_date2") else character()))
    fields <- data[[table]]
    if (version=="local" && table=="filters") fields <- c(fields,"ref")
    if (table=="band_calls") fields <- c(fields,if(version=="local")"band" else "draw")
    if (version=="global" && table %in% c("heldout_tails","crosspair_cov")) fields <- c(fields,"draw")
    raw <- file.path(root,version,"effects",paste0(table,suffix))
    x <- fread(raw,dec=".",na.strings=c("","NA"),colClasses=list(character=
       if(table=="heldout_tails") c("held_date1","held_date2") else character()))
    exact <- grep("^n($|_)|^ctrl_frags_",names(historical),value=TRUE)
    continuous <- setdiff(names(historical)[vapply(historical,is.numeric,TRUE)],c(fields,exact))
    signs <- grep("excess|^cov$|^corr$|^net_",continuous,value=TRUE)
    compare_tables(paste0("28_",version,"_",table),x,historical,fields,continuous,1e-11,1e-13,
                   thresholds=setNames(rep(list(0),length(signs)),signs))
  }
}
# Confirm release-specific sampling. Old global draws are checked
# downstream. Only the second measured reference has original windows.
for (version in c("global","local","corrected","fixed","float32","width_only")) {
  path <- file.path(root,version,"effects")
  jobs <- fread(file.path(path,"selection_trace.tsv.gz"),na.strings="NA")
  files <- list.files(file.path(path,"membership"),pattern="[.]rds$",full.names=TRUE)
  stopifnot(length(files)>0L)
  total <- 0
  for (f in files) {
    m <- readRDS(f)
    for (name in setdiff(names(m),"density")) {
      n <- length(m[[name]]$rows)
      group <- m[[name]]
      labels <- intersect(names(group),c("tail","unweighted","Tmatched"))
      for (k in labels) {
        stopifnot(length(group[[k]])==72L,all(lengths(group[[k]])==ceiling(n/8)))
        total <- total+length(group[[k]])
      }
    }
  }
  stopifnot(nrow(jobs)==total)
  cat(version,"recorded",total,"packed selection sets in",length(files),"analyses\n")
}
