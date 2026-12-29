# From research/R after rerunning 65p01–19 into a fresh destination
# Rscript verification/rna/check_65plinked.R
source("verification/rna/meth_panel_checks.R")
original <- "65_methylation_panels"
connected <- Sys.getenv("METH5_LINK","verification/rna/iterations/65_panels/connected")
files <- list.files(original,recursive=TRUE,pattern="\\.(rds|tsv|tsv\\.gz|png|pdf)$")
absent <- setdiff(files,list.files(connected,recursive=TRUE))
extra <- setdiff(list.files(connected,recursive=TRUE),files)
if (length(absent)+length(extra)) {
  print(list(absent=absent,extra=extra))
  stop("Different file inventory")
}
# Include all three scatter pages. Comparing raster bytes excludes PDF
# generation timestamps and metadata. The page count is checked as well.
pages <- function(path) {
  line <- grep("^Pages:",system2("pdfinfo",shQuote(path),stdout=TRUE),value=TRUE)
  as.integer(sub("^Pages: *","",line))
}
measure <- function(path,page) {
  if (!endsWith(path,".pdf")) return(digest::digest(file=path,algo="sha256"))
  command <- sprintf("set -o pipefail; pdftoppm -r 144 -f %d -l %d -singlefile -png %s | sha256sum",page,page,shQuote(path))
  result <- system2("bash",c("-c",shQuote(command)),stdout=TRUE)
  stopifnot(is.null(attr(result,"status")),length(result)==1L)
  substr(result,1,64)
}
test <- do.call(rbind,lapply(files,function(name) {
  source <- file.path(original,name)
  rerun <- file.path(connected,name)
  is_pdf <- endsWith(name,".pdf")
  if (is_pdf) stopifnot(pages(source)==pages(rerun))
  index <- if (is_pdf) seq_len(pages(source)) else 0L
  do.call(rbind,lapply(index,function(i) data.frame(file=name,page=i,bytes=file.size(source),
        original=measure(source,i),rerun=measure(rerun,i))))
}))
test$match <- test$original==test$rerun
print(table(test$page>0,test$match))
write_precise(test,file.path(proof5,"65p_connected.tsv"))
if(any(!test$match)) {
  print(test[!test$match,])
  stop("Differences between original and connected products")
}
cat(length(files),"products,",sum(test$page>0),"rendered pages verified\n")
