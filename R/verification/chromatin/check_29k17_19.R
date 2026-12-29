source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
# As in 29j06, use 1e-12 absolute and 1e-13 relative for quantiles
# of rate contrasts. As in 29k13–16, allow 1e-10 on fitted weights,
# 2e-8 plus 2e-10 relative for effective sizes and derived estimates.
# Keep denominators, selection, signs of uncertainty and each arm exact.
out <- "29_k36/tables/six"
k <- c("selection","rule")
name <- "six_joint_members.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$landmark,b$landmark))
compare_tables("29k17_members",a,b,c(k,"landmark"),"difference",atol=2e-14,thresholds=list(difference=0))
name <- "six_joint_rates.tsv"
compare_tables("29k17_rates",new(name),old(name),c(k,"subset","endpoint"),
   c("left","right","case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi",
   "fraction_events_captured"),atol=1e-12,rtol=1e-13,thresholds=list(rr=1,rr_lo=1,rr_hi=1))
name <- "six_splits.tsv.gz"
k <- c("scope","selection","mark","step")
v <- c("pick","balance","validation")
compare_tables("29k18_splits",new(name,chars=v),old(name,chars=v),k,
   c("ess_upper","ess_lower","max_smd","chosen","held","other_held","me3","ac","ub","held_RNA"),
   atol=2e-8,rtol=2e-10,thresholds=list(chosen=0,held=0,other_held=0,me3=0,held_RNA=0,max_smd=1e-5))
name <- "six_unsupported.tsv"
compare_tables("29k18_failures",new(name)[,..k],old(name)[,..k],k)
print(merge(new(name),old(name),by=k,suffixes=c("_R","_archived")))
name <- "six_weights.tsv.gz"
w <- new(name)
original <- old(name)
stopifnot(identical(w$landmark,original$landmark))
k <- c("scope","contrast")
compare_tables("29k18_weights",w,original,c(k,"landmark"),c("high","low"),atol=1e-10,
               thresholds=list(high=0,low=0))
name <- "six_outcomes.tsv.gz"
ess <- c("upper_ess","lower_ess")
compare_tables("29k19_outcomes",new(name),old(name),c(k,"outcome"),
     c(ess,"estimate","lower","upper","minimum","maximum"),atol=2e-8,rtol=2e-10,
     thresholds=list(estimate=0,lower=0,upper=0,minimum=0,maximum=0))
name <- "six_cg_libraries.tsv.gz"
compare_tables("29k19_cg",new(name),old(name),c(k,"library","mark_cg"),c(ess,"h","l","diff"),
               atol=2e-8,rtol=2e-10,thresholds=list(diff=0))
name <- "six_chromosome.tsv.gz"
compare_tables("29k19_chromosome",new(name),old(name),c(k,"feature"),
     c(ess,"high","low","difference","chr_lower","chr_upper"),atol=2e-8,rtol=2e-10,
     thresholds=list(chr_lower=0,chr_upper=0))
name <- "six_cg_by_batch.tsv"
compare_tables("29k19_batch",new(name),old(name),c(k,"mark_cg"),grep("^batch",names(new(name)),value=TRUE),
               atol=2e-8,rtol=2e-10,thresholds=list(batch1=0,batch2=0))
print(new("six_outcomes.tsv.gz")[scope=="all" & grepl("balanced",contrast) &
        outcome %in% c("me3_local","rna_held"),.(contrast,outcome,estimate,lower,upper)])
