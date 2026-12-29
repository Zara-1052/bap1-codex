# Rscript verification/rna/check_29t_logit.R
# Preserve the native warnings for every attempt, including failures.
# Require a computed effect exactly where the archived fit had support.
source("verification/rna/takei_checks.R")
source("29_takei/conditional_profiles.R")
inspect <- function(x,assignment,branch,i) {
  messages <- character()
  fit <- tryCatch(withCallingHandlers(overlap_weights(assignment,x),warning=function(e) {
      messages <<- c(messages,conditionMessage(e)); invokeRestart("muffleWarning")
    }),BalanceFailure=function(e)e)
  failure <- inherits(fit,"BalanceFailure")
  data.table(panel=branch,index=i,n=nrow(x),p=ncol(x),failed=failure,
     reason=if (failure) conditionMessage(fit) else NA_character_,
     iterations=if (failure) NA_integer_ else fit$iterations,warnings=length(messages),
     notice=paste(unique(messages),collapse=" | "))
}
records <- list()
for (mode in c("median","fraction")) {
  branch <- paste0("sites_",mode)
  i <- 0L
  for (set in c("single","all")) {
    d <- image_sites(mode,set,TRUE)
    for (field in exposures) {
      group <- outer_sites(d,field)
      for (policy in c("unweighted","local","spatial")) {
        i <- i+1L
        x <- site_design(d[group$keep],field,policy)
        records[[length(records)+1L]] <- inspect(x,group$case,branch,i)
      }
    }
  }
}
d <- image_sites("median","single")
counts <- site_counts(d)
d[,control_A:=rowMeans(counts[,9:10])]
d[,control_B:=rowMeans(counts[,11:12])]
for (panel in names(population_names)) {
  branch <- paste0("conditional_",panel)
  i <- 0L
  v <- normal_profiles(d,panel)
  for (r in 1:2) for (field in unname(spatial_choices)) {
    group <- stratified_quarters(v[[r]],field)
    use <- which(group$keep)
    for (rule in conditional_rules) {
      i <- i+1L
      x <- conditional_design(d[use],v[[r]][use],group$stratum[use],field,rule)
      records[[length(records)+1L]] <- inspect(x,group$upper[use],branch,i)
    }
  }
}
audit <- rbindlist(records)
for (branch in unique(audit$panel)) {
  expected <- fread(file.path(takei_replay,branch,"fits.tsv"),na.strings=c("NA",""))
  rejected <- if ("error" %in% names(expected)) !is.na(expected$error) else rep(FALSE,nrow(expected))
  observed <- audit[panel==branch]
  stopifnot(identical(rejected,observed$failed),all(expected$features==observed$p))
}
print(audit[,.(models=.N,warnings=sum(warnings)),by=.(panel,failed,notice)])
write_precise(audit,"verification/rna/29t_logistic_diagnostics.tsv")
