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
out <- "29_k36/tables"
a <- new("k36count_inputs.tsv")
b <- old("k36count_inputs.tsv")
stopifnot(all(a[tag!="k36me3",path]==b[tag!="k36me3",path]))
compare_tables("29k12_sources",a[,!"path"],b[,!"path"],"tag")
# Every decoded score matrix and count sum uses identical input
# decimals and cumulative order. Log and ratio outputs allow 2e-14
# elementary-function rounding. All signs and missing values exact.
x <- readRDS(file.path(out,"count_positions.rds"))
y <- as.data.table(read_parquet(file.path(retained,"count_positions.parquet")))
stopifnot(identical(x$landmark,y$landmark))
continuous <- grep("_(log|ratio)$",names(x),value=TRUE)
compare_tables("29k12_counts",x,y,"landmark",continuous,atol=2e-14,
                thresholds=setNames(rep(list(0),length(continuous)),continuous))
report <- new("legacy_count_agreement.tsv")
print(report)
stopifnot(all(report$matched==c(403123L,39636L)),all(report$sign_errors==0L),
  max(abs(report$rho-c(.9776222193773073,.9877935554566908)))<2e-14)
