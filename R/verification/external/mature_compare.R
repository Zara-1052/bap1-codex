source("verification/core/compare.R")
source("88_maturation/maturation_sites.R")
data.table::setDTthreads(1L)
source_review <- "../reviews/synthesis_maturation"
prior <- file.path(source_review,"results")
kept <- file.path(mature_work,"retained/synthesis_maturation")
replayed <- "verification/external/iterations/88"
audit <- file.path(replayed,"audit/complete")
paired <- file.path(replayed,"pairwise/profiles")
mature_file <- function(name,folder=mature_tables) {
  suffix <- if (grepl("(_sums|^(cg|cac)_assignments)$",name)) ".tsv.gz" else ".tsv"
  file.path(folder,paste0(name,suffix))
}
# Data are compared to the isolated pre-export values and also
# their exact archived serialization. Exact integers, assignment
# labels, extrema and coverage required. Use 2e-9 points plus
# 1e-10 relative for accumulated weights and percentile intervals.
# This is well below the original 1e-7 point check. Fractional
# fits use the same rule and expose amplification separately.
measure_test <- function(name,keys,exact=character(),folder=audit,
                    x=read_tsv(mature_file(name)),atol=2e-9,rtol=1e-10) {
  old <- read_parquet(file.path(folder,"raw",paste0(name,".parquet")))
  stopifnot(!anyDuplicated(old[keys]),!anyDuplicated(x[keys]))
  file_hash <- function(path) {
    if (!endsWith(path,".gz")) return(tools::md5sum(path)[[1]])
    f <- gzfile(path,"rb")
    on.exit(close(f))
    digest::digest(readBin(f,"raw",2e7),algo="md5",serialize=FALSE)
  }
  stopifnot(file_hash(mature_file(name,file.path(folder,"results")))==file_hash(mature_file(name,prior)))
  ids <- c(keys,exact,"n","possible","chroms","core_n","mid_n","outer_n","chrom","size","threshold","mature",
      "age","sample","source","ref","profile","outside","low","high","column","arm","label","band",
      "code","comparison","assignment","pool","metric","term","panel","support","young","selection","group")
  real <- setdiff(names(old)[vapply(old,is.numeric,TRUE)],ids)
  compare_tables(x,old,name,keys,real,atol,rtol)
}
