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
out <- "29_polycomb/tables/matching"
# Same bounds as 29e1–2 for the native likelihood solve. Keep
# all input rows, failed comparisons and effective sample sizes.
# The historical source column is upcast when multiple scores mix.
for (scope in c("training","holdout","all")) {
  prefix <- paste0("forecast_",scope,"_main_")
  tag <- paste0("29e34_",scope,"_")
  keys <- c("score","mode")
  a <- new(paste0(prefix,"unsupported.tsv"))
  b <- old(paste0(prefix,"unsupported.tsv"))
  compare_tables(paste0(tag,"failed"),a[,..keys],b[,..keys],keys)
  why <- merge(a,b,by=keys,suffixes=c("_R","_historical"))
  write_precise(why,file.path("verification/chromatin/fields",paste0(tag,"failure_reasons.tsv")))
  print(why[,.(n=.N),by=.(reason_R,reason_historical)])
  name <- paste0(prefix,"support.tsv")
  a <- new(name)
  b <- old(name)
  fields <- setdiff(names(a),c(keys,"n","score_n","n_upper","n_lower"))
  compare_tables(paste0(tag,"support"),a,b,keys,fields,atol=2e-8,rtol=2e-10)
  name <- paste0(prefix,"weights.tsv.gz")
  a <- new(name)
  b <- old(name)
  stopifnot(identical(a$landmark,b$landmark))
  compare_tables(paste0(tag,"weights"),a,b,c(keys,"landmark"),c("source","w_high","w_low"),
                   atol=1e-10,thresholds=list(w_high=0,w_low=0))
  name <- paste0(prefix,"balance.tsv.gz")
  compare_tables(paste0(tag,"balance"),new(name),old(name),c(keys,"feature"),
                 c("unweighted_smd","weighted_smd"),atol=2e-8)
  name <- paste0(prefix,"effects.tsv")
  compare_tables(paste0(tag,"effects"),new(name),old(name),c(keys,"feature"),
                 c("high","low","difference","chr_lower","chr_upper"),atol=2e-8,
                 thresholds=list(chr_lower=0,chr_upper=0))
  name <- paste0(prefix,"ratios.tsv")
  a <- new(name)
  numeric <- setdiff(names(a),c(keys,"positive","window"))
  compare_tables(paste0(tag,"ratios"),a,old(name),c(keys,"window"),numeric,
                 atol=2e-8,thresholds=list(ratioD=0,ratio_low=0,ratio_high=0))
  name <- paste0(prefix,"samples.tsv")
  compare_tables(paste0(tag,"samples"),new(name),old(name),c(keys,"window","track"),
                c("upper","lower","log2contrast"),atol=2e-8,thresholds=list(log2contrast=0))
}
