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
# Same-interval means use binary64. The double log2 and percentile
# differences allow 3e-14 absolute. All ranks and position keys are exact.
x <- readRDS("29_k36/tables/legacy/assigned.rds")
y <- as.data.table(read_parquet(file.path(retained,"assigned.parquet")))
stopifnot(identical(x$old_gene,y$old_gene),identical(x$anchor,y$anchor))
fields <- c("reported","fdr",grep("^(k36me|me3|ac|ub|atac).*_(ratio|d)$",names(x),value=TRUE))
compare_tables("29k09_assigned",x,y,c("anchor","old_gene"),fields,
               atol=3e-14,thresholds=setNames(rep(list(0),length(fields)),fields))
# Every interior field was stored at binary32. Compare decoded values
# exactly, including zero-site missingness and the primary sample roster.
x <- readRDS("29_polycomb/tables/interior/interior.rds")
y <- as.data.table(read_parquet(file.path(retained,"interior.parquet")))
stopifnot(identical(x$ensembl,y$ensembl),identical(x$definition,y$definition))
compare_tables("29b9_interior",x,y,c("ensembl","definition"),names(x)[vapply(x,is.double,TRUE)])
print(x[,.(n=.N,tiles=sum(tiles),no_common=sum(ncg==0L)),by=definition])
