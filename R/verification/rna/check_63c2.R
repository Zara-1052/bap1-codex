# From research/R   Rscript verification/rna/check_63c2.R
source("verification/rna/check_table.R")
base <- "63_chromatin_identity/tables"
recount <- "63_chromatin_identity/corrected"
files <- c("bam_counts.tsv","calibration.tsv","calibration_model.tsv","conversion_factors.tsv",
           "bigwig_calibrated.tsv")
audit <- read.delim(file.path(recount,"mate_exclusions.tsv"))
cat(sum(audit$old_raw),"observations in",nrow(audit),"library windows. Below threshold",
    sum(audit$excluded),"\n")
checks <- lapply(files,function(name) {
  x <- read.delim(file.path(recount,name))
  original <- read.delim(file.path(base,name))
  compare_sheet(x,original,name,atol=0,rtol=0)
})
sha <- function(dir) vapply(files,function(name)
  digest::digest(file=file.path(dir,name),serialize=FALSE,algo="sha256"),"")
hashes <- data.frame(file=files,initial=sha(base),recount=sha(recount))
hashes$equal <- hashes$initial==hashes$recount
write.table(hashes,"verification/rna/63c2_hashes.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(hashes[c("file","equal")])
write_checks(do.call(rbind,checks),"verification/rna/63c2.tsv")
