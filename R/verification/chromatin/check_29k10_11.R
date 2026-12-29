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
out <- "29_k36/tables/legacy"
# Omission interval endpoints include the inverse t CDF and Fisher
# transforms. Keep groups, missingness, numerical signs and all seven
# or eight published digits stable.
for (scope in c("training","holdout","all")) {
  prefix <- paste0("gene_units_",scope)
  name <- paste0(prefix,"_n.tsv")
  compare_tables(paste0("29k10_",scope),new(name),old(name),"subset","median_expression",
                 atol=2e-12,rtol=5e-14)
  name <- paste0(prefix,"_trace.tsv.gz")
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$ensembl,y$ensembl))
  compare_printed(paste0("29k10_trace_",scope),x,y,"ensembl","%.8g",names(x)[vapply(x,is.double,TRUE)])
  name <- paste0(prefix,".tsv")
  compare_tables(paste0("29k11_",scope),new(name),old(name),c("subset","x","y"),
      c("rho","low","high"),atol=2e-10,thresholds=list(rho=0,low=0,high=0))
}
print(new("gene_units_all.tsv")[subset=="old_both" & grepl("^(me2_fold|site)",x) &
        grepl("me3_fold|k36me3",y)])
