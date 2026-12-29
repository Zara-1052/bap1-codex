# From research/R   Rscript verification/rna/check_67r1.R
source("shared/precision.R")
out <- "67_snp_blocks/redteam/counts"
old <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/opus/redteam")
data.table::setDTthreads(1L)
inputs <- read.delim(file.path(out,"inputs.tsv"))
names <- read.table(file.path(old,"srr_names.txt"),col.names=c("srr","library"))
stopifnot(nrow(inputs)==nrow(names),identical(inputs$library,names$library[match(inputs$srr,names$srr)]))
# Check exact byte streams after decompression, not gzip timestamps.
decode <- function(path) {
  stream <- if (endsWith(path,".gz")) gzfile(path,"rb") else file(path,"rb")
  on.exit(close(stream))
  bytes <- readBin(stream,raw(),n=50000000L)
  stopifnot(length(bytes)<50000000L)
  bytes
}
audit <- list()
for (srr in inputs$srr) {
  for (key in c("mb","elem","hist","tot")) {
    name <- paste0(key,"_",srr,".tsv",if (key %in% c("mb","elem")) ".gz" else "")
    x <- decode(file.path(out,name))
    y <- decode(file.path(old,"counts",name))
    audit[[name]] <- data.frame(srr,key,file=name,rows=sum(x==as.raw(10))-1L,equal=identical(x,y),
      r_sha=digest::digest(x,algo="sha256",serialize=FALSE),
      reference_sha=digest::digest(y,algo="sha256",serialize=FALSE))
  }
}
result <- do.call(rbind,audit)
write_precise(result,"verification/rna/67r1.tsv")
print(aggregate(rows~key,result,sum))
print(table(result$key,result$equal))
stopifnot(all(result$equal),nrow(inputs)==37L)
qc <- read.delim(file.path(out,"quality_keys.tsv"))
print(colSums(qc[c("records","distinct","first_low","high","both","at_250")]))
