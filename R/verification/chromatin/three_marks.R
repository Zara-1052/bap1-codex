# Original released files for initial, isolated replay outputs
# for the unarchived conditioning branch. Each passed stage must
# precede downstream comparisons. Do not use archived answers
# as the new calculated data.
out <- "29_residue/tables"
replay <- Sys.getenv("BAP1_RESIDUE_REPLAY")
stopifnot(nzchar(replay))
re_files <- file.path(replay,"results")
re_old <- function(name) {
  if (grepl("_ub_",name,fixed=TRUE)) record(re_files,name) else old(name)
}
re_compare <- function(label,name,keys,value,atol=1e-9,rtol=1e-10,thresholds=list()) {
  x <- new(name)
  y <- re_old(name)
  if (is.function(value)) value <- value(y)
  compare_tables(label,x,y,keys,value,atol,rtol,thresholds=thresholds)
}
re_zero <- function(keys) setNames(as.list(rep(0,length(keys))),keys)
re_count_fields <- c("start","end","center","in_760","ctrl_total","mut_total",
      "assigned_higher","assigned_lower","verified_higher","verified_lower",
      "verified_direction_higher","verified_direction_lower","confirmations","length")
re_numeric <- function(d) setdiff(names(d)[vapply(d,is.numeric,TRUE)],re_count_fields)
