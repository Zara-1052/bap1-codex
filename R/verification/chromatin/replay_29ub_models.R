# Refit the original optional H2AK119ub models in an unused directory.
# The fragment and coding stages of replay_29ub.py create the 12-library
# input tables. Only the two fixed gene rosters come from the archive.
library(data.table)
root <- normalizePath(Sys.getenv("BAP1_UB_REPLAY"),mustWork=TRUE)
stopifnot(startsWith(root,paste0(normalizePath(Sys.getenv("TMPDIR")),"/")))
input <- "../investigations/polycomb"
file <- file.path(input,"code/coding_models.R")
script <- readLines(file)
cat("Original",file,digest::digest(file=file,algo="sha256"),"\n")
stopifnot(sum(startsWith(script,"root <-"))==1L,sum(startsWith(script,"args <-"))==1L)
# Limit paths to the private replay and capture each unrounded fitted
# table in addition to the source's 15-digit serialization.
script[startsWith(script,"root <-")] <- 'stopifnot(dir.exists(root))'
script[startsWith(script,"args <-")] <- 'args <- "ub"'
line <- which(startsWith(script,"savetab <-"))
script[line] <- paste0(script[line],'\n  stopifnot(!file.exists(file.path(root,name)))\n  saveRDS(x,file.path(root,paste0(name,".rds")))')
for (name in c("coding_genes.tsv.gz","coding_references.tsv.gz")) {
  stopifnot(file.copy(file.path(input,"results",name),root,overwrite=FALSE))
}
path <- file.path(root,"models_ub_isolated.R")
stopifnot(!file.exists(path))
writeLines(script,path)
source(path)
cat("Completed original H2AK119ub fits in",root,"\n")
