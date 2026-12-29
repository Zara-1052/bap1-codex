source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_raw/public_pairs.R")
out <- "29_normal_reference/tables/alignment"
logs <- "../investigations/polycomb/logs"
x <- new("parmar_complete.tsv")
compare_tables("29no22_summary",x,old("parmar_complete.tsv"),"accession")
compare_tables("29no22_integrity",new("parmar_integrity.tsv"),old("parmar_integrity.tsv"),"run")
compare_tables("29no20_metadata",record("29_coding/tables","parmar_libraries.tsv"),old("parmar_libraries.tsv"),"accession")
identities <- record("29_coding/tables","parmar_sources.tsv")
trace <- readLines(file.path(logs,"parmar_metadata.log"))
stopifnot(all(paste(basename(identities$path),identities$sha256) %in% trace))
pilot <- readLines(file.path(logs,"parmar_pilot.log"))
first <- new("trimming.tsv")[1L]
stopifnot(any(grepl(first$trim1,pilot,fixed=TRUE)),any(grepl(first$trim2,pilot,fixed=TRUE)),
      first$pairs==2881612,first$spots==3000000L)
attempts <- new("steps.tsv")
stopifnot(nrow(attempts)==140L,identical(attempts[outcome!="completed",step],c(1L,13L,39L,47L,67L,95L,115L)))
slices <- new("range_overlap.tsv")
stopifnot(identical(unique(slices[in_both==TRUE,spot]),3000001:3000002),
    any(grepl("overlap agrees",readLines(file.path(logs,"parmar_ranges.log")))),
    any(grepl("all 5000 pairs, retained 2023",readLines(file.path(logs,"parmar_skip.log")))))
# Check the logged mapping units against independent per-part receipts.
recorded <- new("alignment_units.tsv")
stages <- new("trimming.tsv")
metrics <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen")
expected <- list()
for (run_name in x$accession) {
  parts <- jsonlite::fromJSON(file.path(reference,paste0(run_name,"_parmar_parts.json")),simplifyVector=FALSE)
  for (part in parts) {
    y <- rbindlist(lapply(part$units,as.data.table))
    y[,c("run","partition"):=list(run_name,part$part)]
    observed <- stages[run==run_name & partition==part$part]
    stopifnot(all(unlist(part$trim$bounds)==c(observed$start,observed$end)),
              identical(observed$trim1,part$trim$hashes[[1L]]),identical(observed$trim2,part$trim$hashes[[2L]]))
    for (k in metrics) stopifnot(sum(y[[k]])==part[[k]])
    expected[[paste(run_name,part$part)]] <- y
  }
}
original <- rbindlist(expected)
columns <- names(original)
compare_tables("29no21_offsets",recorded[,..columns],original,c("run","partition","offset"))
# All directions, mark/tag assignments, template hash, mate and spot
# denominators are recoverable. Hit counts are implied by each recorded
# zero total, not independently read from FASTQ.
screen <- new("reported_prefixes.tsv")
historical <- rbindlist(lapply(unique(screen$accession),function(id) old(paste0(id,"_KMetStat.tsv"))))
compare_tables("29no23_standards",screen,historical,c("accession","mate","mark","tag","direction"))
# Restore the original compact file encoding from the retained pairs.
np <- reticulate::import("numpy",convert=FALSE)
pa <- reticulate::import("pyarrow",convert=FALSE)
for (run_name in x$accession) {
  pairs <- as.data.table(read_parquet(file.path(retained,"parmar",paste0(run_name,".parquet"))))
  stream <- pa$BufferOutputStream()
  write_adult_pairs(pairs,stream)
  buffer <- stream$getvalue()
  encoded <- as.raw(array_from_file(np$frombuffer(buffer,dtype="uint8")))
  fresh <- digest::digest(encoded,algo="sha256",serialize=FALSE)
  cat(run_name,"re-encoded",nrow(pairs),"pairs in",length(encoded),"bytes",fresh,"\n")
  stopifnot(fresh==x[accession==run_name,sha],length(encoded)==x[accession==run_name,bytes])
  rm(pairs,buffer,encoded,stream)
  gc()
}
cat("All four retained files verified. Original spot, trimming and mapping evidence restricted to saved records.\n")
