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
source("shared/measurements.R")
out <- "29_polycomb/tables/matching"
# R glm.fit and statsmodels solve the same unpenalized likelihood,
# with different QR pivots and convergence rules. Require 1e-10
# absolute agreement on normalized individual weights and 2e-8 on
# derived summaries and chromosome limits, with exact membership,
# weight support, nulls and substantive limit signs.
for (scope in c("training","holdout","all")) {
  prefix <- paste0("branch_",scope,"_")
  tag <- paste0("29e12_",scope,"_")
  keys <- c("grouping","mode")
  support <- paste0(prefix,"support.tsv")
  a <- new(support)
  b <- old(support)
  if ("reason" %in% names(b)) {
    print(a[!is.na(reason)])
    print(b[!is.na(reason)])
    why <- merge(a[!is.na(reason),.(grouping,mode,native=reason)],
                 b[!is.na(reason),.(grouping,mode,historical=reason)],by=keys,all=TRUE)
    write_precise(why,file.path("verification/chromatin/fields",paste0(tag,"failures.tsv")))
    a[,reason:=!is.na(reason)]
    b[,reason:=!is.na(reason)]
  }
  compare_tables(paste0(tag,"support"),a,b,keys,
      c("ess_high","ess_low","max_high","max_low","high_cut","low_cut"),atol=2e-8,rtol=2e-10)
  name <- paste0(prefix,"weights.tsv.gz")
  a <- new(name)
  b <- old(name)
  # The source score was saved as a binary32 round-trip decimal.
  b[,source:=float32(source)]
  stopifnot(identical(a$landmark,b$landmark))
  compare_tables(paste0(tag,"weights"),a,b,c(keys,"landmark"),c("w_high","w_low"),
               atol=1e-10,thresholds=list(w_high=0,w_low=0))
  name <- paste0(prefix,"balance.tsv")
  compare_tables(paste0(tag,"balance"),new(name),old(name),c(keys,"feature"),
                 c("unweighted_smd","weighted_smd"),atol=2e-8)
  name <- paste0(prefix,"effects.tsv")
  compare_tables(paste0(tag,"effects"),new(name),old(name),c(keys,"feature"),
                 c("high","low","difference","chr_lower","chr_upper"),atol=2e-8,
                 thresholds=list(chr_lower=0,chr_upper=0))
}
