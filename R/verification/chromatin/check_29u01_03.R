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
library(jsonlite)
source("29_raw/public_pairs.R")
out <- "29_raw/tables/adult_sources"
logs <- "../investigations/polycomb/logs"
name <- "public_me3.tsv"
compare_tables("29u01_libraries",new(name),old(name),"accession")
files <- new("metadata_inputs.tsv")
log <- readLines(file.path(logs,"metadata.log"))
stopifnot(all(files$request %in% log),all(paste(files$sha256,files$file,sep="  ") %in% log))
tools <- new("software.tsv")
info <- readLines(file.path(logs,"raw_adult.log"),warn=FALSE)
for (i in which(endsWith(tools$path,".bt2")))
  stopifnot(any(endsWith(info,paste(tools$path[i],tools$sha256[i]))))
name <- "raw_me3_summary.tsv"
measured <- new(name)
archived <- old(name)
stopifnot(identical(measured$accession,archived$accession))
compare_tables("29u02_depth",measured,archived,"accession")
schedule <- new("processing_attempts.tsv",chars="part")
stopifnot(nrow(schedule)==67L,identical(schedule[completed==FALSE,log],c("chunk_34.log","chunk_35.log")),
          identical(schedule[part=="0009" & accession=="SRR37101548",completed],c(FALSE,FALSE,TRUE)))
chunks <- new("processed_chunks.tsv",chars="part")
stopifnot(nrow(chunks)==59L,!anyDuplicated(chunks,by=c("accession","part")))
inputs <- new("public_me3.tsv")
for (run in measured$accession) {
  files <- new(paste0(run,"_availability.tsv"))
  row <- inputs[accession==run]
  stopifnot(all(files$single_process==(run=="SRR37101551")),all(files$source==paste0(row$label,"R",1:2,".fastq.gz")),
            all(files$md5==c(row$md51,row$md52)),all(files$bytes==c(row$size1,row$size2)))
  witness <- fromJSON(file.path(reference,paste0(run,"_aligned.json")))
  a <- measured[accession==run]
  for (field in names(witness)) stopifnot(a[[field]]==witness[[field]])
  q <- chunks[accession==run]
  for (field in c("all_pairs","proper","autosomes","sex_x","sex_y","mapq30","disagree_tlen"))
    stopifnot(isTRUE(all.equal(sum(q[[field]]),a[[field]])))
  cat(run,"verified",nrow(q),"whole or split records, staged mates",sum(files$staged),"\n")
}

# Verify the new upstream binary writer with the actual retained
# integer fragments. This cannot recover the assignments of removed
# SAM records. Use an in-memory stream for the compressed round trip.
np <- reticulate::import("numpy",convert=FALSE)
pa <- reticulate::import("pyarrow",convert=FALSE)
for (run in measured$accession) {
  values <- as.data.table(read_parquet(file.path(retained,"fragments",paste0(run,".parquet"))))
  stream <- pa$BufferOutputStream()
  write_adult_pairs(values,stream)
  buffer <- stream$getvalue()
  encoded <- as.raw(array_from_file(np$frombuffer(buffer,dtype="uint8")))
  fresh <- digest::digest(encoded,algo="sha256",serialize=FALSE)
  cat(run,"serialized",length(encoded),"bytes",fresh,"\n")
  stopifnot(fresh==measured[accession==run,hash])
  gc()
}
cat(sum(measured$autosomes),"retained autosomal fragments. Alignment and trimming remain unverified.\n")
