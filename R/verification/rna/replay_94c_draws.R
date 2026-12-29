# Rscript verification/rna/replay_94c_draws.R in mariner_env, astra-R.
# Preserve the original 3000-order sample identities before each fit.
folder <- file.path("verification/rna/iterations/chipseeker",Sys.getenv("VERIFIER_REPLAY","verifier"))
target <- file.path(folder,"results")
stopifnot(dir.exists(target),!file.exists(file.path(target,"draws.tsv")))
code <- readLines("../reviews/opus_audit/chipseeker/verify/code/rerun_chipseeker.R")
i <- grep("^args <- commandArgs",code)
stopifnot(length(i)==1L,!any(grepl("unlink[(]|system[(]|file.remove",code)))
code[i] <- "args <- c(folder,target)"
i <- grep("x <- x[seqnames",code,fixed=TRUE)
code <- append(code,"  x[,source_row:=.I]",after=i-1L)
i <- grep("x <- x[sample",code,fixed=TRUE)
code <- append(code,"  selected[[lab]] <- x",after=i)
selected <- list()
data.table::setDTthreads(1L)
eval(parse(text=code))
data.table::fwrite(data.table::rbindlist(selected,idcol="label"),file.path(target,"draws.tsv"),sep="\t")
