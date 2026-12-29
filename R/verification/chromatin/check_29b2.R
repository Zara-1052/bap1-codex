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
out <- "29_polycomb/tables/landmarks"
sets <- new("window_summary.tsv")
# Both releases store these values at binary32. Check every decoded
# value exactly. No change to sign, missingness, key, order or count.
for (i in seq_len(nrow(sets))) {
  key <- paste(sets$assay[i],sets$window[i],sep="_")
  d <- readRDS(file.path(out,paste0(key,".rds")))
  r <- as.data.table(read_parquet(file.path(retained,paste0(key,".parquet"))))
  stopifnot(all(d$row==r$row),identical(names(d),names(r)))
  compare_tables(paste0("29b2_",key),d,r,"row",setdiff(names(d),c("row","start","end","ncg","nref","cpg")))
  cat(key,sum(d$ncg==0L),"no common CpG\n")
}
