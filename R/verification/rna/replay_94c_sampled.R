# Rscript verification/rna/replay_94c_sampled.R from research/R in mariner_env with astra-R.
# As in replay_94c_draws.R, preserve the unobserved sample order.
# Also capture the original labels and full v2 predictions before counting them.
folder <- file.path("verification/rna/iterations/chipseeker",Sys.getenv("VERIFIER_REPLAY","verifier"))
target <- file.path(folder,Sys.getenv("SAMPLE_REPLAY","full_draws"))
stopifnot(!dir.exists(target),dir.create(target))
code <- readLines("../reviews/opus_audit/chipseeker/verify/code/rerun_chipseeker.R")
i <- grep("^args <- commandArgs",code)
stopifnot(length(i)==1L,!any(grepl("unlink[(]|system[(]|file.remove",code)))
code[i] <- "args <- c(folder,target)"
i <- grep("x <- x[seqnames",code,fixed=TRUE)
code <- append(code,"  x[,source_row:=.I]",after=i-1L)
i <- grep("x <- x[sample",code,fixed=TRUE)
code <- append(code,"  selected[[lab]] <- x",after=i)
i <- grep("    exact <-",code,fixed=TRUE)
code <- append(code,'    captured[[paste(lab,tss)]] <- a',after=i-1L)
selected <- captured <- list()
data.table::setDTthreads(1L)
eval(parse(text=code))
saveRDS(list(draws=selected,annotations=captured,v2=g,v2_annotation=a),file.path(target,"sampled.rds"))
