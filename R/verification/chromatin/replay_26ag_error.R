# verification/chromatin/replay_26ag_error.R
# Recreate the surviving error line on independently measured profiles.
# The earlier file was replaced. Its log records the failing attribute.
# Working directory: research/R
# Rscript verification/chromatin/replay_26ag_error.R
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
folder <- "26_igg/tables/matched"
d <- fread(file.path(folder,"quiet_inputs.tsv.gz"))[variant=="quiet_all",.(lm=arithmetic,map=ubmap)]
pd <- reticulate::import("pandas",convert=FALSE)
stats <- reticulate::import("scipy.stats",convert=FALSE)
table <- pd$DataFrame(reticulate::r_to_py(as.data.frame(d)))
attempt <- tryCatch({
    stats$pearsonr(table$lm,table$map)
    "unexpected success"
  },python.builtin.TypeError=function(e)strsplit(conditionMessage(e),"\n",fixed=TRUE)[[1L]][1L])
old <- readLines("../reviews/opus_audit/igg_new/verify/logs/mb_shape_masked_attempt1_failed.log")
cat("Previous:",grep("^TypeError:",old,value=TRUE),"\nReplay:",attempt,"\n")
stopifnot(attempt %in% old)
correct <- cor(d$lm,d$map)
reported <- fread(file.path(folder,"mb_shape_masked.tsv"))[variant=="quiet_all",r_mean_vs_map]
stopifnot(abs(correct-reported)<1e-13)
cat("Explicit access to the corrected column gives",correct,"\n")
