# From research/R after connected R4 cycle   Rscript verification/rna/check_65mlinked.R
source("verification/rna/meth_context_checks.R")
original <- "65_methylation_context"
connected <- file.path(capture4,"connected")
files <- list.files(original,recursive=TRUE,pattern="\\.(rds|tsv|tsv\\.gz|png|pdf)$")
stopifnot(setequal(files,list.files(connected,recursive=TRUE)))
digest4 <- function(path) {
  if (endsWith(path,".pdf")) {
    rendered <- tempfile("65m")
    status <- system2("pdftoppm",c("-r","144","-singlefile","-png",shQuote(path),shQuote(rendered)))
    stopifnot(status==0)
    path <- paste0(rendered,".png")
  }
  digest::digest(file=path,algo="sha256")
}
compare <- do.call(rbind,lapply(files,function(file) {
  path <- file.path(original,file)
  data.frame(file,bytes=file.size(path),rendered=endsWith(file,".pdf"),original=digest4(path),
             connected=digest4(file.path(connected,file)))
}))
compare$match <- compare$original==compare$connected
write_precise(compare,file.path(audit4,"65m_connected.tsv"))
print(table(compare$rendered,compare$match))
if(!all(compare$match)) {
  print(subset(compare,!match))
  stop("Investigate changed products")
}
cat(nrow(compare),"connected outputs verified\n")
