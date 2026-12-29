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
fields <- c("assign_k","baseline_k_ids","verify_k")
id <- c("method","assignment","split")
for (rule in c("median","zero")) {
  path <- file.path(replay,rule)
  tag <- paste0("29mr01_",rule)
  prefix <- paste0("methyl_groups_",rule,"_")
  mr_check(paste0(tag,"_first"),paste0(prefix,"first_assignment.tsv.gz"),c("landmark","assignment"),
        c("me1","k36","cut_m","cut_k"),tol=1e-12,rel=0,chars=fields)
  status <- solver_checks(tag,paste0(prefix,"support.tsv"),id,path,fields)
  mr_check(paste0(tag,"_failed"),paste0(prefix,"failed.tsv"),id)
  mr_check(paste0(tag,"_means"),paste0(prefix,"means.tsv"),c(id,"group"),
        exact="raw_n",thresholds=list(checked_m=0,checked_k=0),tol=1e-9,rel=1e-10,chars=fields)
  mr_check(paste0(tag,"_balance"),paste0(prefix,"balance.tsv"),id,tol=1e-9,rel=0,chars=fields)
  mr_check(paste0(tag,"_weights"),paste0(prefix,"weights.tsv.gz"),c("landmark","method","nomination"),
        four_arms,thresholds=mr_zero(four_arms),tol=1e-9,rel=0)
  plan <- record(path,"captured.tsv",chars=fields)
  labels <- readRDS(file.path(out,paste0(prefix,"groups.rds")))
  w <- readRDS(file.path(out,paste0(prefix,"individual.rds")))
  stopifnot(ncol(w)==nrow(plan),all(status$method==plan$method),all(status$assignment==plan$assignment),
        all(status$split==plan$split),identical(rownames(w),rownames(labels)))
  details <- rbindlist(lapply(seq_len(nrow(plan)),function(i) {
    j <- plan$split[i]+1L+36L*(plan$assignment[i]=="P78")
    fit_checks(path,plan$index[i],labels[,j],w[,i])
  }))
  print(details[,.(sites=sum(n),errors=sum(mismatch),max_gap=max(max_abs))])
  write_precise(cbind(status[,..id],details),file.path(proof,paste0(tag,"_weights_by_split.tsv")))
}
