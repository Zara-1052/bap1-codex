# Rscript verification/chromatin/check_connected_counts.R from research/R
# Compare separate 20d runs using R-generated and supplied anchors.
# The original 20d checks already compare each supplied-input result with
# the reference. This check requires integer identity between both reruns.
library(data.table)
setDTthreads(1L)
fresh <- Sys.getenv("BAP1_SITE_DIRECTORY")
initial <- "20_fragments/tables/site_counts"
stopifnot(nzchar(fresh),!identical(normalizePath(fresh),normalizePath(initial)))
new <- readRDS(file.path(fresh,"panels.rds"))
old <- readRDS(file.path(initial,"panels.rds"))
for (name in names(new)) {
  x <- new[[name]]
  y <- old[[name]]
  stopifnot(identical(names(x),names(y)),nrow(x)==nrow(y))
  for (field in names(x)) {
    a <- x[[field]]
    b <- y[[field]]
    stopifnot(identical(is.na(a),is.na(b)))
    if (is.factor(a)) a <- as.character(a)
    if (is.factor(b)) b <- as.character(b)
    if (any(a!=b,na.rm=TRUE)) stop("Unexpected ",field," change in ",name)
  }
}
metadata <- fread(file.path(initial,"libraries.tsv"))
stopifnot(identical(metadata,fread(file.path(fresh,"libraries.tsv"))))
checks <- rbindlist(lapply(metadata$sample,function(id) {
  file <- paste0(id,".rds")
  current <- readRDS(file.path(fresh,file))
  old <- readRDS(file.path(initial,file))
  stopifnot(identical(dimnames(current),dimnames(old)),identical(dim(current),dim(old)))
  mismatch <- colSums(current!=old)
  if (any(mismatch>0L)) stop("Inspect ",id," column ",names(which(mismatch>0L))[1L])
  totals <- paste0(id,".tsv")
  stopifnot(identical(fread(file.path(fresh,totals)),fread(file.path(initial,totals))))
  cat(id,length(current),"counts exact after reconnecting chapter 40, 41 and 42\n")
  data.table(sample=id,field=names(mismatch),n=nrow(current),different=mismatch)
}))
fwrite(checks,"verification/chromatin/20_connected_counts.tsv",sep="\t")
print(checks[,.(libraries=uniqueN(sample),n=sum(n),different=sum(different))])
