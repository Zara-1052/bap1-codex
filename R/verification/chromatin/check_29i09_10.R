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
out <- "29_regions/tables"
# Same fit and effect bounds as the previous predictive comparisons.
# Ensure exact success/failure including every sparse held-out model,
# with recorded native and archived warnings kept separately.
k <- c("score","scope","model")
name <- "regional_balance.tsv"
a <- new(name)
b <- old(name)
compare_tables("29i09_balance",a[,!"reason"],b[,!"reason"],k,
   c("low_cut","high_cut","ess_high","ess_low","max_high","max_low","max_smd"),
   atol=2e-8,rtol=2e-10,thresholds=list(max_smd=1e-5))
failed <- merge(a[supported==FALSE],b[supported==FALSE],by=k,suffixes=c("_R","_historical"))
print(failed[,.N,by=.(reason_R,reason_historical)])
write_precise(failed,file.path("verification/chromatin/fields","29i09_failures.tsv"))
name <- "regional_weights.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$landmark,b$landmark))
compare_tables("29i09_weights",a,b,c(k,"landmark"),c("upper","lower"),atol=1e-10,
    thresholds=list(upper=0,lower=0))
name <- "regional_libraries.tsv.gz"
compare_tables("29i10_signals",new(name),old(name),c(k,"stage","mark","region","track"),
    c("upper","lower","ratio"),atol=2e-8,rtol=2e-10,thresholds=list(ratio=0))
name <- "regional_effects.tsv.gz"
compare_tables("29i10_effects",new(name),old(name),c(k,"stage","mark","region"),
   c("estimate","low","high","welch_low","welch_high","minimum","maximum","cross_min","cross_max"),
   atol=2e-8,rtol=2e-10,thresholds=list(estimate=0,low=0,high=0,welch_low=0,welch_high=0,minimum=0,maximum=0))
name <- "regional_covariates.tsv.gz"
compare_tables("29i10_covariates",new(name),old(name),c(k,"measure"),
    c("upper","lower","difference","low","high"),atol=2e-8,rtol=2e-10,
    thresholds=list(low=0,high=0))
print(new("regional_effects.tsv.gz")[stage=="adult" & mark=="me3" & scope=="all" &
  score=="outer_P21mP7" & region=="center_minus_outer",.(model,estimate,low,high)])
