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
# K36 independent splits inherit 29e3's unpenalized overlap model.
# Allow 2e-8 + 2e-10 relative on effective sizes, weighted responses
# and paired limits, 1e-10 on individual weights, and 2e-10 on rank
# intervals as in 29k11. All groups, support and reported limits
# relative to zero are discrete checks. Check seven-digit gene export.
for (scope in c("training","holdout","all")) {
  out <- "29_k36/tables/splits"
  prefix <- paste0("k36_",scope,"_")
  tag <- paste0("29k13_",scope,"_")
  keys <- c("mark","mode")
  name <- paste0(prefix,"splits.tsv")
  x <- new(name,chars=c("select","validate"))
  y <- old(name,chars=c("select","validate"))
  compare_tables(paste0(tag,"splits"),x,y,c(keys,"run"),
     c("high_cut","low_cut","ess_high","ess_low","max_high","max_low","worst_imbalance"),
     atol=2e-8,rtol=2e-10,thresholds=list(worst_imbalance=1e-5))
  name <- paste0(prefix,"effects.tsv.gz")
  compare_tables(paste0(tag,"effects"),new(name),old(name),c(keys,"run","outcome"),
                 c("high","low","diff"),atol=2e-8,rtol=2e-10)
  name <- paste0(prefix,"weights.tsv.gz")
  stopifnot(identical(new(name)$landmark,old(name)$landmark))
  compare_tables(paste0(tag,"weights"),new(name),old(name),c(keys,"landmark"),
                 c("w_high","w_low"),atol=1e-10,thresholds=list(w_high=0,w_low=0))
  tag <- paste0("29k14_",scope,"_")
  name <- paste0(prefix,"library.tsv")
  compare_tables(paste0(tag,"library"),new(name),old(name),c(keys,"metric","endpoint"),
      c("estimate","lower","upper","minimum","maximum"),atol=2e-8,rtol=2e-10,
      thresholds=list(estimate=0,lower=0,upper=0,minimum=0,maximum=0))
  name <- paste0(prefix,"readouts.tsv")
  compare_tables(paste0(tag,"readouts"),new(name),old(name),c(keys,"endpoint","window","track"),
      c("upper","lower","log2contrast"),atol=2e-8,rtol=2e-10,thresholds=list(log2contrast=0))
  name <- paste0(prefix,"chromosomes.tsv")
  compare_tables(paste0(tag,"chromosomes"),new(name),old(name),c(keys,"feature"),
      c("high","low","difference","chr_lower","chr_upper"),atol=2e-8,rtol=2e-10,
      thresholds=list(chr_lower=0,chr_upper=0))

  out <- "29_k36/tables/scales"
  prefix <- paste0("k36scale_genes_",scope)
  name <- paste0(prefix,".tsv")
  compare_tables(paste0("29k15_",scope),new(name),old(name),c("subset","x","y"),
     c("rho","low","high"),atol=2e-10,thresholds=list(rho=0,low=0,high=0))
  name <- paste0(prefix,"_data.tsv.gz")
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$ensembl,y$ensembl))
  compare_printed(paste0("29k15_",scope,"_trace"),x,y,"ensembl","%.7g",
                 c("expression","k36me2_nos8_ratio","k36me2full_nos8_ratio","k36me3_six_ratio",
                   "k36me2_d","k36me3_d"))
  prefix <- paste0("k36scale_",scope)
  tag <- paste0("29k16_",scope,"_")
  keys <- c("mark","score","mode")
  name <- paste0(prefix,"_unsupported.tsv")
  x <- new(name)
  y <- old(name)
  compare_tables(paste0(tag,"unsupported"),x[,..keys],y[,..keys],keys)
  if (nrow(x)) print(merge(x,y,by=keys,suffixes=c("_R","_archived")))
  for (what in c("windows","means","local")) {
    suffix <- if (what=="local") "" else paste0("_",what)
    name <- paste0(prefix,suffix,".tsv")
    x <- new(name)
    y <- old(name)
    extra <- if (what=="means") "feature" else "window"
    fields <- setdiff(names(x),c(keys,extra,"n","lower","upper","positive"))
    compare_tables(paste0(tag,what),x,y,c(keys,extra),fields,atol=2e-8,rtol=2e-10,
                   thresholds=list(ratioD=0,ratio_low=0,ratio_high=0))
  }
}
print(new("k36scale_all.tsv")[mode=="expression",.(score,n,rho,ratioD,ratio_low,ratio_high,rna_held)])
