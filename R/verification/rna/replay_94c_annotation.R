# Rscript verification/rna/replay_94c_annotation.R in mariner_env, astra-R.
# This source script takes two paths and writes only the selected output.
folder <- file.path("verification/rna/iterations/chipseeker",Sys.getenv("ANNOTATION_REPLAY","review"))
directed <- file.path(folder,c("regions.tsv.gz","annotated.tsv.gz"))
stopifnot(file.exists(directed[1]),!file.exists(directed[2]))
code <- readLines("../reviews/opus_audit/chipseeker/code/annotate.R")
index <- grep("^args <- commandArgs",code)
stopifnot(length(index)==1L,!any(grepl("unlink[(]|system[(]|file.remove",code)))
code[index] <- "args <- directed"
data.table::setDTthreads(1L)
eval(parse(text=code))
