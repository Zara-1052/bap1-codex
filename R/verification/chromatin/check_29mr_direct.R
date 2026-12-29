source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/four_marks.R")
# Confirm the additional direct result by replaying the maker
# of the 29l4 branch from its original fragment interfaces.
out <- group_root
path <- file.path(replay,"direct")
prefix <- "methyl_disjoint_direct_"
fields <- c("choose_m","choose_k","baseline_k_ids","verify_k")
id <- c("split","fold")
status <- solver_checks("29mr_direct",paste0(prefix,"balance.tsv"),id,NULL,fields)
mr_check("29mr_direct_fail",paste0(prefix,"unsupported.tsv"),id)
mr_check("29mr_direct_outcomes",paste0(prefix,"assignments.tsv.gz"),c(id,"group"),
       exact=c("n","baseline_m_id","verify_m"),thresholds=list(checked_m=0,checked_k=0),
       tol=1e-9,rel=1e-10,chars=fields)
mr_check("29mr_direct_weights",paste0(prefix,"weights.tsv.gz"),c("landmark","split"),
        four_arms,thresholds=mr_zero(four_arms),tol=1e-9,rel=0)
plan <- four_plan()
labels <- readRDS(file.path(out,paste0(prefix,"groups.rds")))
details <- record(path,"captured.tsv",chars=fields)
panel <- four_panel("direct")
stopifnot(nrow(details)==nrow(plan),all(details$split==plan$split),all(details$fold==plan$fold))
checks <- lapply(seq_len(nrow(plan)),function(i) {
  x <- group_features(panel$d,panel$m,panel$k,plan[i])$data
  stopifnot(all(x$group==labels[,i]))
  fit <- balance(x,x$group,panel$common,pair_terms$M,pair_terms$K,min_ess=40)
  fit_checks(path,details$index[i],x$group,rowSums(fit$weights))
})
tab <- rbindlist(checks)
print(tab[,.(sites=sum(n),errors=sum(mismatch),max_gap=max(max_abs))])
write_precise(cbind(plan[,..id],tab),file.path(proof,"29mr_direct_weights_by_split.tsv"))
