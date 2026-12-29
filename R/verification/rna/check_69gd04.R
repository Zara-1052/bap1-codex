# verification/rna/check_69gd04.R
# Rscript verification/rna/check_69gd04.R from research/R in mariner_env
source("shared/precision.R")
source("shared/geo_records.R")
chapter <- "69_granule_dna"
reference <- "../investigations/granule_dna/results"
proof <- "verification/rna"
checks <- lapply(c("BS","all"),function(mode) {
  file <- paste0("event_checks_",mode,".tsv")
  measured <- read.delim(file.path(chapter,"tables",file))
  ref <- read.delim(file.path(reference,file))
  stopifnot(identical(measured,ref))
  log <- readLines(paste0("../logs/granule_verify_",mode,".log"))
  printed <- with(measured,paste(run,events_checked,agreeing_events,excluded_pairs,overlap,mate_disagrees))
  stopifnot(identical(printed,grep("^SRR",log,value=TRUE)))
  data.frame(mode,rows=nrow(measured),spots=sum(measured$example_pairs),
             calls=sum(measured$events_checked),admitted=sum(measured$agreeing_events),
             excluded=sum(measured$excluded_pairs),overlap=sum(measured$overlap),
             disagreement=sum(measured$mate_disagrees),all_exact=TRUE)
})
verified <- do.call(rbind,checks)
print(verified)
write_precise(verified,file.path(proof,"69gd04.tsv"))

# Exercise the local archive parser against the same three partial and
# one final chunk from the probe. The original C++ had a single stream.
run <- "SRR38318579"
root <- Sys.getenv("BAP1_GRANULE_RECOVERY",file.path(chapter,"recovery"))
probe <- file.path(root,"probe",run)
ref <- file.path(Sys.getenv("GRANULE_REPLAY",file.path(proof,"iterations/granule/probes")),run)
paths <- list.files(probe)
stopifnot(length(paths)==22L,identical(paths,list.files(ref)))
actual <- vapply(file.path(probe,paths),file_sha,"",USE.NAMES=FALSE)
target <- vapply(file.path(ref,paths),file_sha,"",USE.NAMES=FALSE)
if (!identical(actual,target)) {
  print(paths[actual!=target])
  stop("Chunked binary output mismatch")
}
write_precise(data.frame(run,file=paths,sha256=actual,byte_exact=TRUE),file.path(proof,"69gd04b.tsv"))
cat("Four unequal chunks reproduced all",length(paths),"probe files including counters and raw lines\n")
