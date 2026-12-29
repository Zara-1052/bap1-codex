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
source("29_methyl/k36_adjustment.R")
columns <- c("choose_m","choose_k","baseline_k_ids","verify_k")
id <- c("kind","split","fold")
details <- list()
for (population in c("main","genes")) {
  minimum <- if (population=="genes") 20 else 40
  path <- file.path(replay,paste0("tri_",population,Sys.getenv("BAP1_FOUR_SUFFIX")))
  groups <- readRDS(file.path(group_root,paste0("methyl_disjoint_",population,"_groups.rds")))
  history <- record(path,"captured.tsv",chars=columns)
  for (suite in names(k36_tests)) {
    tag <- paste("29mr12",population,suite,sep="_")
    prefix <- paste0("methyl_tri_",population,"_",suite,"_")
    checks <- solver_checks(tag,paste0(prefix,"checks.tsv.gz"),id,path,columns,minimum)
    mr_check(paste0(tag,"_failed"),paste0(prefix,"unsupported.tsv"),id)
    mr_check(paste0(tag,"_arms"),paste0(prefix,"arms.tsv.gz"),c(id,"arm"),
       exact=c("n","baseline_m_id","verify_m"),thresholds=list(checked_m=0,checked_k=0),
       tol=1e-9,rel=1e-10,chars=columns)
    mr_check(paste0(tag,"_weights"),paste0(prefix,"weights.tsv.gz"),
       c("kind","landmark"),four_arms,thresholds=mr_zero(four_arms),tol=1e-9,rel=0)
    selected <- history[checks,on=id]
    stopifnot(nrow(selected)==nrow(checks),!anyNA(selected$index),all(selected$n==nrow(groups)))
    w <- readRDS(file.path(out,paste0(prefix,"individual.rds")))
    stopifnot(identical(rownames(w),rownames(groups)),ncol(w)==nrow(selected))
    one <- rbindlist(lapply(seq_len(nrow(selected)),function(i) {
      j <- selected$split[i]*36L+selected$fold[i]+1L
      fit_checks(path,selected$index[i],groups[,j],w[,i])
    }))
    details[[tag]] <- cbind(population=population,suite=suite,checks[,..id],one)
    print(one[,.(sites=sum(n),errors=sum(mismatch),max_gap=max(max_abs))])
    if (suite=="component") {
      current <- record("29_residue/tables","sensitivity_checks.tsv")
      compare_tables(paste0(tag,"_input"),current[which(current$population==get("population",envir=.GlobalEnv)),!"population"],
         old(paste0(prefix,"diagnostics.tsv")),"half",c("rho","fraction_negative"),1e-12)
    }
  }
}
all <- rbindlist(details)
print(all[,.(fits=.N,sites=sum(n),errors=sum(mismatch),max_gap=max(max_abs)),by=.(population,suite)])
write_precise(all,file.path(proof,"29mr12_by_fit.tsv.gz"))
