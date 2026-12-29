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
# The input weights are checked independently in 29e, 29j and 29k.
# The same unpenalized fit tolerance applies to paired estimates and
# effective sizes here. Use a tighter relative bound for raw CPM and
# require exact integers, IDs, pair sets, signs and selections.
source("shared/measurements.R")
out <- "29_raw/tables"
for (mark in c("early","ring","adult","me1","ac")) {
  name <- paste0("fragment_sites_",mark,".tsv.gz")
  a <- new(name)
  b <- old(name)
  stopifnot(identical(a$landmark,b$landmark),identical(a$key,b$key))
  compare_tables(paste0("29r02_sites_",mark),a,b,c("landmark","mode","key"),"CPM",atol=2e-13,rtol=2e-14)
  name <- paste0("fragment_readouts_",mark,".tsv.gz")
  compare_tables(paste0("29r02_signals_",mark),new(name),old(name),c("group","mode","region","key"),
       c("high_cpm","low_cpm","logratio"),atol=2e-8,rtol=2e-10,thresholds=list(logratio=0))
  name <- paste0("fragment_effects_",mark,".tsv.gz")
  k <- c("group","mode","region","cohort")
  a <- new(name)
  b <- old(name)
  fields <- setdiff(names(a),c(k,"n","n_high","n_low"))
  compare_tables(paste0("29r02_effects_",mark),a,b,k,fields,atol=2e-8,rtol=2e-10,
    thresholds=setNames(rep(list(0),length(fields)),fields))
}
# The additional ub stage lacks an archived estimate. Recheck every
# CPM against its integer count and registered depth. The seven K4
# libraries cannot support complete paired tests in this framework.
a <- new("extension/fragment_sites_ub.tsv.gz")
depth <- record("29_coding/tables/extension","fragment_depth_ub.tsv")
for (method in unique(a$mode)) {
  x <- a[mode==method]
  den <- depth[[method]][match(x$key,depth$key)]
  stopifnot(all(x$raw/den*1e6==x$CPM | abs(x$raw/den*1e6-x$CPM)<1e-12))
}
z <- new("extension/fragment_effects_ub.tsv.gz")
stopifnot(nrow(z)==612L,all(z$n==6L),nrow(new("unpaired_k4.tsv"))==7L)
cat("Additional ub",nrow(a),"site values and",nrow(z),"estimates. Incomplete K4 roster preserved\n")
name <- "early_fragment_check.tsv"
a <- new(name)
b <- old(name)
# Pandas prints the shortest round-tripping value for each single
# precision level difference. Recover that exact source field.
b[,level_difference:=float32(level_difference)]
compare_tables("29r03_early",a,b,c("mode","definition","scope","pop"),c("rho","adult_rho"),
               atol=2e-13,thresholds=list(rho=0,adult_rho=0))
print(a[mode=="map30" & scope=="all"])
print(new("raw_support.tsv"))
