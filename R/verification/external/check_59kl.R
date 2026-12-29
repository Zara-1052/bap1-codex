# Rscript verification/external/check_59kl.R
# Exact observed positions, hits, bins, individual weights, cutoffs and
# denominators. Allow 2e-11 for cross-products and direct omission sums,
# 2e-13 relative for effective sizes, and 5.02e-11 relative for 11 digits.
source("verification/core/compare.R")
source("59_masking/rematching.R")
data.table::setDTthreads(1L)
old <- "../investigations/masking/results"
played <- "verification/external/iterations/59/rematch"
keys <- c("tag","scenario","adjustment","early","adult","test_sex","arm")
terms <- c("lab_logc","lab_logFC",rematch_dna,"young_logFC","older_logFC","full_logc","full_logFC")
tests <- list()
for (kind in c("libraries","support","estimates","curves","bins","omissions")) {
  file <- paste0("checked_",kind)
  path <- file.path(mask_tables,file)
  binary <- kind %in% c("bins","omissions")
  x <- if (binary) readRDS(paste0(path,".rds")) else read_tsv(paste0(path,".tsv.gz"))
  ref <- read_parquet(file.path(played,paste0(file,".parquet")))
  id <- switch(kind,libraries=c("tag","scenario","group","reference","run"),
      support=keys,estimates=c("tag","scenario","adjustment","arm","term"),
      curves=c("pair","early","arm","variable","cut"),bins=c(keys,"site"),omissions=c(keys,"omit"))
  approx <- switch(kind,libraries="cpm",support=c("mass","ess","max_weight",terms),
      estimates=c("value","low","high"),curves="cdf",bins=character(),omissions=terms)
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(ref[id]))
  tests[[kind]] <- compare_tables(x,ref,kind,id,approx,2e-11,2e-13)
  if (!binary) {
    archived <- read_tsv(file.path(old,paste0(file,".tsv.gz")))
    label <- paste(kind,"printed")
    # The printed comparison must apply the 11-digit export to the
    # cut coordinate too. Above, the binary grid still has zero tolerance.
    printable <- x
    if (kind=="curves") printable$cut <- as.numeric(sprintf("%.11g",x$cut))
    tests[[label]] <- compare_tables(printable,archived,label,id,approx,2e-11,5.02e-11)
  }
  if (kind=="estimates") {
    for (study in c("ub_6","ub_3")) {
      y <- read_tsv(file.path(mask_tables,paste0("rematch_",study,"_estimates.tsv.gz")))
      subset <- x[x$tag==study & x$adjustment=="original", ]
      id <- c("scenario","arm","term")
      desired <- y[match(do.call(paste,subset[id]),do.call(paste,y[id])),c(id,"value","lo","hi")]
      names(desired) <- c(id,"value","low","high")
      label <- paste(study,"59j")
      tests[[label]] <- compare_tables(subset[names(desired)],desired,label,id,approx,2e-11)
    }
  }
}
for (f in c("checked_libraries.tsv.gz","recount_pools.tsv","recount_assays.tsv")) {
  paths <- file.path(c(mask_tables,"verification/external/iterations/59/pool_coercion"),f)
  stopifnot(length(unique(tools::md5sum(paths)))==1)
}
save_comparison(do.call(rbind,tests),"verification/external/59kl.tsv")
