# From research/R run   Rscript verification/rna/check_19k.R
source("verification/rna/check_table.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
files <- list.files(ref,pattern = "^mellen_.*\\.tsv")
checks <- lapply(files,function(file) {
  cat(file,"\n")
  a <- read_check(file.path(out,file))
  b <- read_check(file.path(ref,file))
  if (file == "mellen_notes.tsv") {
    # The archive writer quotes strings containing quotation marks.
    a <- read.delim(file.path(out,file),check.names = FALSE)
    b <- read.delim(file.path(ref,file),check.names = FALSE)
  }
  key <- switch(file,mellen_length_conflicts.tsv.gz = "refseq",mellen_matched.tsv.gz = "gid",NULL)
  compare_sheet(a,b,file,key)
})
write_checks(do.call(rbind,checks),"verification/rna/19k.tsv")
