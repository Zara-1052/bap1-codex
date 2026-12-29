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
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
folder <- "verification/chromatin/iterations/29c22_supplied"
before <- record(folder,"influence_input.tsv")
after <- new("influence_input.tsv")
stopifnot(before$path=="../investigations/polycomb/results/marker_same_threshold.bed.tsv.gz",
          after$path=="29_marker/tables/marker_same_threshold.bed.tsv.gz",
          after$sha256==fingerprint(after$path),before$sha256==fingerprint(before$path))
x <- fread(before$path)
y <- fread(after$path)
stopifnot(identical(names(x),names(y)),nrow(x)==nrow(y))
for (name in names(x)) if (!identical(x[[name]],y[[name]])) stop("Different order or value for ",name)
print(x[,.N,by=.(mark,group)])
files <- sub("^.*  ","",readLines(file.path(folder,"before.sha256")))
stopifnot(length(files)==14L)
checked <- data.table(file=files,initial=fingerprint(file.path(folder,files)),fresh=fingerprint(file.path(out,files)))
checked[,same:=initial==fresh]
print(checked[,.(count=.N),by=same])
write_precise(checked,"verification/chromatin/fields/29c22_reconnection.tsv")
stopifnot(all(checked$same))
cat(nrow(y),"input BED rows verified. All products byte-identical.\n")
