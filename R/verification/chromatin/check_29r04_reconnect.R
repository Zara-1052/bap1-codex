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
# Compare both releases directly. The changed input receipt is the
# only expected difference. Every RING1B output must be byte-identical.
source("29_coding/gene_regions.R")
out <- "29_raw/tables"
folder <- "verification/chromatin/iterations/29r04_supplied"
supplied <- record(folder,"event_annotation_source.tsv")
fresh <- new("event_annotation_source.tsv")
stopifnot(supplied$input=="../investigations/polycomb/results/events_all_annotations.tsv.gz",
          fresh$input=="29_contacts/tables/events_all_annotations.tsv.gz",
          supplied$sha256==fingerprint(supplied$input),fresh$sha256==fingerprint(fresh$input))
fields <- c("landmark","chrom","center","relative_new","nearest_name","nearest_type","all_name",
            "all_gene_type","coding_body_names")
x <- fread(fresh$input,na.strings=c("NA",""),select=fields)
y <- fread(supplied$input,na.strings=c("NA",""),select=fields)
stopifnot(identical(x$landmark,y$landmark))
compare_tables("29r04_connected_annotation",x,y,"landmark")
files <- list.files(folder,pattern="^ring_")
stopifnot(length(files)==29L)
checks <- data.table(file=files,prior=fingerprint(file.path(folder,files)),current=fingerprint(file.path(out,files)))
checks[,same:=prior==current]
write_precise(checks,"verification/chromatin/fields/29r04_reconnection.tsv")
print(checks[,.(n=.N),by=same])
if (any(!checks$same)) {
  print(checks[same==FALSE])
  stop("Changed downstream results after reconnecting gene labels")
}
print(fresh)

