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
source("29_visibility/visibility.R")
out <- visibility_root
x <- new("visibility_summit.tsv.gz")
y <- old("visibility_summit.tsv.gz")
stopifnot(identical(x$landmark,y$landmark))
continuous <- setdiff(visibility_fields,"interruptions")
compare_tables("29v01_summit",x,y,"landmark",continuous,atol=2e-15,
     thresholds=setNames(rep(list(c(0,1)),length(continuous)),continuous))
raw <- new("summit_counts.tsv.gz")
expected <- y[,.(landmark,m401=round(mask401*401),m1001=round(mask1001*1001),masked=round(fraction*bp),
       mid=round(clear_mid*bp),longest=round(clear_max*bp),runs=interruptions,
       u180=round(usable180*bp),u350=round(usable350*bp))]
compare_tables("29v01_integer_counts",raw,expected,"landmark")
cat(nrow(x)*4001*2,"possible fragment positions and lengths counted\n")

