# Rscript verification/external/connected49/replay_index.R
# Isolate the earlier wrong-index R variant on the same reconstructed
# measurements as the second 49c run. This is for verification only.
old <- "verification/dna/iterations/49c_wrong_index"
folder <- "verification/external/connected49/wrong_index"
dir.create(file.path(folder,"fits"),recursive=TRUE,showWarnings=FALSE)
code <- readLines(file.path(old,"section_49c_refit_weights.R"))
code <- sub('source("49_four_dna/refit_groups.R")','source(file.path(old,"refit_groups.R"))',code,fixed=TRUE)
code <- sub('tables <- "49_four_dna/tables"','tables <- "49_four_dna/connected"',code,fixed=TRUE)
code <- sub('out <- file.path(tables,"fits")','out <- file.path(folder,"fits")',code,fixed=TRUE)
code <- sub('file.path(tables,"fit_summary.tsv")','file.path(folder,"fit_summary.tsv")',code,fixed=TRUE)
stopifnot(any(grepl("wrong_index",old)),any(grepl("49_four_dna/connected",code)))
writeLines(code,file.path(folder,"redirected_replay.R"))
source(file.path(folder,"redirected_replay.R"),local=TRUE)
