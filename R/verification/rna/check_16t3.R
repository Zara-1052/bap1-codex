# From research/R in mariner_env run   Rscript verification/rna/check_16t3.R
source("shared/formats.R")
x <- readRDS("16_external_rna/tables/coverage_historical_control_inputs.rds")
records <- list()
for (age in names(x)) {
  stem <- file.path("verification/rna/reference_16t",age)
  stopifnot(identical(x[[age]]$gid,readLines(paste0(stem,"_ids.txt"))))
  for (field in c("x","y","residual")) {
    a <- x[[age]][[field]]
    b <- read_npy(paste0(stem,"_",field,".npy"))
    stopifnot(identical(dim(a),dim(b)))
    records[[length(records)+1L]] <- data.frame(age,field,column = colnames(a),n = nrow(a),
       mismatches = colSums(a != b),max_abs = apply(abs(a-b),2,max))
  }
}
report <- do.call(rbind,records)
write.table(report,"verification/rna/16t3.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
print(report[report$mismatches > 0, ])
stopifnot(all(report$mismatches == 0))
cat(nrow(report),"columns of design, response and residuals agree exactly\n")
