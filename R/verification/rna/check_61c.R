# From research/R in mariner_env   Rscript verification/rna/check_61c.R
source("verification/rna/state_tables.R")
fine <- read61("fine.rds")
path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/state_mixture/fine.i4")
original <- matrix(readBin(path,integer(),length(fine),size=4L,endian="little"),nrow=nrow(fine))
write_checks(rbind(check61("pseudotime.tsv"),
  check61("fine.i4",as.data.frame(fine),as.data.frame(original))),"verification/rna/61c.tsv")
