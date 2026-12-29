# Rscript verification/external/check_59_staging.R
# This is a synthetic staging check only. No public archives are
# used and no file is removed. Retire one isolated folder by moving
# it aside to test the independence of the remaining hard links.
source("59_masking/local_alignment.R")
source("shared/precision.R")
base <- tempfile("mask_staging_",tmpdir=Sys.getenv("TMPDIR",tempdir()))
dir.create(base,recursive=TRUE)
report <- c("fastp.html","fastp.json")
mates <- c("0001.trim1.fq.gz","0001.trim2.fq.gz")
cases <- list()
for (fixed in c(FALSE,TRUE)) for (source_first in c(TRUE,FALSE)) {
  folder <- file.path(base,paste0("reports_",fixed,"_source_",source_first))
  src <- file.path(folder,"source")
  dst <- file.path(folder,"shared")
  dir.create(src,recursive=TRUE)
  for (f in c(mates,report)) writeBin(charToRaw(paste("staging test",f)),file.path(src,f))
  receipt <- list(hashes=as.list(setNames(vapply(file.path(src,mates),file_sha,""),mates)))
  stage_mates(src,dst,receipt,reports=fixed)
  stage_mates(src,dst,receipt,reports=fixed)
  files <- if (fixed) c(mates,report) else mates
  same <- function(name) {
    stat <- system2("stat",c("-c","%d:%i",shQuote(file.path(c(src,dst),name))),stdout=TRUE)
    stopifnot(length(stat)==2L)
    stat[1]==stat[2]
  }
  stopifnot(all(vapply(files,same,TRUE)))
  if (source_first) stopifnot(file.rename(src,file.path(folder,"finished_source")))
  missing <- sum(!file.exists(file.path(dst,report)))
  stopifnot(missing==if (fixed) 0L else 2L)
  # The mate content change is local to this synthetic case. Its
  # source and destination links initially point to the same file.
  path <- file.path(dst,mates[1])
  initial <- readBin(path,"raw",file.size(path))
  writeBin(charToRaw("fail if consumed"),path)
  failure <- tryCatch({verify_trim(dst,receipt,reports=fixed);""},error=conditionMessage)
  stopifnot(startsWith(failure,"Mate digest differs"))
  writeBin(initial,path)
  verify_trim(dst,receipt,reports=fixed)
  stopifnot(file.rename(dst,file.path(folder,"finished_destination")))
  if (!source_first) verify_trim(src,receipt)
  cases[[basename(folder)]] <- data.frame(fixed,source_first,matched_inodes=length(files),
              reports_missing=missing,rejected=failure,restart=TRUE)
}
result <- do.call(rbind,cases)
print(result)
write_precise(result,"verification/external/59_staging.tsv")
