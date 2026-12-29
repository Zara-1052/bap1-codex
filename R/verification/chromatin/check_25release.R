# Rscript verification/chromatin/check_25release.R
# The original commit f3e434e is not in the available Git object store.
# Use the original blob and MD5 receipts, four-file patch and retained
# preaudit files. Do all patching inside an isolated new workspace folder.
source("verification/chromatin/compare_tables.R")
audit <- "../reviews/opus_audit/fix_rerun"
folder <- file.path(audit,"verify/results")
out <- "verification/chromatin"
work <- tempfile("chromatin_release_",tmpdir=Sys.getenv("TMPDIR",tempdir()))
dir.create(work,recursive=TRUE)
bytes <- function(path) readBin(path,"raw",n=file.size(path))
blob <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  b <- bytes(path)
  digest::digest(c(charToRaw(paste("blob",length(b))),as.raw(0),b),serialize=FALSE,algo="sha1")
}
received <- fread(file.path(folder,"check4_superseded.tsv"),na.strings=c("NA",""))
code <- received[is_code==TRUE,path]
for (name in code) {
  destination <- file.path(work,name)
  dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(file.path("..",name),destination))
}
# Check current code hashes before reversing any change. No Git writes.
source_hashes <- vapply(file.path(work,code),blob,"")
stopifnot(all(source_hashes==received$commit_blob[match(code,received$path)]))
rc <- system2("patch",c("--batch","--reverse","--fuzz=0","-p1","--directory",shQuote(work)),
              stdin=file.path(audit,"results/code_changes.patch"))
stopifnot(rc==0L)
old_hashes <- vapply(file.path(work,code),blob,"")
code_review <- received[is_code==TRUE,.(path,parent_blob,commit_blob)]
code_review[,reconstructed_blob:=unname(old_hashes)]
code_review[,current_blob:=unname(source_hashes)]
stopifnot(all(code_review$reconstructed_blob==code_review$parent_blob))
fwrite(code_review,file.path(out,"25_historical_code.tsv"),sep="\t")
print(code_review)
# Confirm the old copies independently against their recorded blob IDs.
released <- received[is_code==FALSE]
released[,old_verified:=vapply(file.path("..",superseded_path),blob,"")==parent_blob]
released[,current_blob:=vapply(file.path("..",path),blob,"")]
released[,current_matches_rerun:=current_blob==commit_blob]
released[,current_matches_receipt:=current_blob==live_blob]
released[,preaudit_blob:=vapply(file.path("..",sub("[.]halfpair$",".preaudit",superseded_path)),blob,"")]
released[,preaudit_matches_rerun:=preaudit_blob==commit_blob]
fwrite(released,file.path(out,"25_historical_copies.tsv"),sep="\t",na="NA")
stopifnot(all(released$old_verified))
print(released[current_matches_receipt==FALSE,.(path,current_matches_rerun,preaudit_matches_rerun)])
added <- fread(file.path(folder,"check4_superseded_added.tsv"))
added[,retained:=file.exists(file.path("..",superseded))]
added[,stored_blob:=vapply(file.path("..",superseded),blob,"")]
added[,current_blob:=vapply(file.path("..",live),blob,"")]
added[,same_now:=stored_blob==current_blob]
stopifnot(all(added$retained))
fwrite(added,file.path(out,"25_added_copies.tsv"),sep="\t")
cat(nrow(released),"verified parent blobs and",nrow(added),"retained half-pair snapshots\n")

# The historical script stripped lines containing CreationDate, preserving
# all other bytes, including the PDF's compressed image and font streams.
strip_date <- function(raw) {
  pos <- grepRaw("CreationDate",raw,fixed=TRUE,all=TRUE)
  breaks <- which(raw==as.raw(10L))
  keep <- rep(TRUE,length(raw))
  for (i in pos) {
    left <- max(c(0L,breaks[breaks<i]))+1L
    right <- min(c(length(raw),breaks[breaks>i]))
    keep[left:right] <- FALSE
  }
  raw[keep]
}
reference <- fread(file.path(folder,"check5_figures.tsv"))
observed <- rbindlist(lapply(reference$file,function(name) {
  path <- file.path("..",name)
  released <- file.path(dirname(path),"superseded",basename(path))
  half <- bytes(paste0(released,".halfpair"))
  pre <- bytes(paste0(released,".preaudit"))
  checksum <- digest::digest(pre,serialize=FALSE,algo="md5")
  stopifnot(checksum==reference[file==name,md5_f3e434e])
  data.table(file=name,md5_f3e434e=checksum,eq_halfpair=identical(pre,half),
             eq_preaudit=TRUE,eq_live=identical(pre,bytes(path)),
             eq_halfpair_wo_CreationDate=if(endsWith(name,".pdf")) identical(strip_date(pre),strip_date(half)) else NA)
}))
compare_tables("25_release_drawings",observed,reference,"file")
# Source text that can be checked now, alongside the audit's saved grep result.
for (name in c("figure_main.py","figure_polycomb.py")) {
  script <- readLines(file.path("../investigations/ub_composition/code",name))
  selected <- grep("(set_title|[.]text[(]|label=|fig[.]text)",script)
  selected <- selected[grepl("[0-9]",sub("^[^(]*[(]","",script[selected]))]
  print(data.table(file=name,line=selected,annotation=substr(trimws(script[selected]),1L,160L)))
}
