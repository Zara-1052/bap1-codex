# From research/R   Rscript verification/rna/check_67ab.R
source("verification/rna/check_table.R")
reference <- "../reviews/opus_audit/snp_blocks"
out <- "67_snp_blocks/tables"
input <- read.delim("67_snp_blocks/mgp_files.tsv")
old <- readLines(file.path(reference,"logs/download_vcfs_v2.log"))
urls <- read.delim("../manifests/inputs.tsv",check.names=FALSE)
prefix <- unlist(urls[grep("REL-1505",urls[[1]]),4])
stopifnot(nrow(input)==13L,length(prefix)==1L,identical(input$url,paste0(prefix,input$filename)))
for (i in 1:13) {
  expected <- with(input,paste(filename[i],"OK",md5[i],bytes[i]))
  stopifnot(sum(grepl(expected,old,fixed=TRUE))==1L)
}
new <- read.delim(file.path(out,"libraries.tsv"))
expected <- read.delim(file.path(reference,"results/libraries.tsv"),na.strings=c("","NA"))
checks <- list(library=compare_sheet(new,expected,"BAMs and run metadata"))
index <- read.delim(file.path(out,"sex_idxstats.tsv"))
index$Y_per_auto <- as.numeric(sprintf("%.3e",index$Y_per_auto))
index$X_per_auto <- as.numeric(sprintf("%.4f",index$X_per_auto))
checks$sex <- compare_sheet(index,file.path(reference,"results/sex_idxstats.tsv"),
                            "sex markers",atol=0,rtol=0)
atac <- read.delim(file.path(out,"atac_coverage.tsv"))
atac$ratio <- as.numeric(sprintf("%.4f",atac$ratio))
checks$atac <- compare_sheet(atac,read.delim(file.path(reference,"results/bap1_atac_coverage.tsv"),skip=1),
                             "alternate ATAC segment",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/67ab.tsv")
