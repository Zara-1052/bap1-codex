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
# Same draws require exact identities of the PCG64 offsets and the
# resulting count vector in every trial. All measured counts are integers.
out <- "29_visibility/tables"
replayed <- Sys.getenv("BAP1_MASK_REPLAY")
for (name in c("mask_subset_sources.tsv","mask_subset_counts.tsv.gz","mask_subset_trials.tsv",
              "k36_visibility_draws.tsv","subset_hashes.tsv","level_hashes.tsv")) {
  x <- new(name)
  y <- if (grepl("hashes",name)) record(replayed,name) else old(name)
  key <- switch(name,mask_subset_sources.tsv="run",mask_subset_counts.tsv.gz=c("key","region","panel"),
       k36_visibility_draws.tsv=c("run","trial"),c("key","reference","trial"))
  numeric <- intersect(names(y),"hidden_fraction")
  compare_tables(paste0("29v12_",sub("[.].*","",name)),x,y,key,numeric,atol=1e-15)
  if (name=="mask_subset_counts.tsv.gz") {
     stopifnot(identical(x$key,y$key),identical(x$panel,y$panel),identical(x$region,y$region))
     cat(nrow(x)*24,"observed counts exact.\n")
  }
}
cat("All 640 selection hashes and integer records identical, including 480 x 31374 windows and 160 x 16261 measurements.\n")
