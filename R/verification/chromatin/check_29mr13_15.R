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
bounds <- mr_zero(c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"))
all <- list()
for (cohort in c("main","genes")) for (family in names(k36_tests)) {
  prefix <- paste0("methyl_tri_",cohort,"_",family,"_")
  tag <- paste("29mr13",cohort,family,sep="_")
  id <- c("kind","outcome","mode","scale","contrast")
  mr_check(paste0(tag,"_effects"),paste0(prefix,"effects.tsv"),id,thresholds=bounds)
  mr_check(paste0(tag,"_samples"),paste0(prefix,"samples.tsv.gz"),c(id,"sample"),"log_level",
            tol=1e-9,rel=0)
  mr_check(paste0(tag,"_paired"),paste0(prefix,"comparisons.tsv"),c("reference",setdiff(id,"mode")),
           thresholds=bounds)
  path <- file.path(replay,paste0("tri_",cohort,Sys.getenv("BAP1_FOUR_SUFFIX")))
  z <- record(path,paste0(prefix,"checks.tsv.gz"),
      chars=c("choose_m","choose_k","baseline_k_ids","verify_k"))
  all[[tag]] <- z[,.(population=cohort,suite=family,bfgs_precision_stops=sum(!bfgs_success),
       max_smd=max(max_smd),max_final_gradient=max(final_gradient),max_weight_change=max(max_weight_change)),by=kind]
}
id <- c("population","suite","kind")
mr_check("29mr14_markers","methyl_tri_contrasts.tsv",c(id,"contrast"),tol=1e-9,rel=0)
mr_check("29mr15_counts","methyl_tri_compact.tsv",c(id,"outcome","contrast"),exact="sample_size",
         thresholds=bounds,tol=1e-9,rel=0)
x <- new("methyl_tri_verification.tsv")
y <- old("methyl_tri_verification.tsv")
fields <- c(id,"fits","min_ess","min_avg_ess","verified","max_difference")
compare_tables("29mr15_summary",x[,..fields],y[,..fields],id,c("min_ess","min_avg_ess","max_difference"),1e-9,1e-10)
solver <- rbindlist(all)
compare_tables("29mr15_solver",solver,y[fits>0L,names(solver),with=FALSE],id,
               c("max_smd","max_final_gradient","max_weight_change"),1e-12)
print(solver[,.(initial_flags=sum(bfgs_precision_stops),max_smd=max(max_smd),
                largest_change=max(max_weight_change))])
identity <- new("unchanged_public_coverage.tsv")
before <- record(proof,"29mr13_rowmeans.tsv")
stopifnot(all(identity$max_abs==0),all(identity$residual_sum==0),all(before$max_abs<1e-12),
           all(before$residual_sum>0),sum(x$verified)==450L,max(x$max_difference)<1e-9)
log <- readLines("logs/chromatin/replay_29mr.history.1.log")
stopifnot(sum(log=="AssertionError")==2L)
print(identity)
print(before)
write_precise(merge(x,solver,by=id,all.x=TRUE,suffixes=c("_R","_SciPy")),
              file.path(proof,"29mr15_solver_differences.tsv"))
