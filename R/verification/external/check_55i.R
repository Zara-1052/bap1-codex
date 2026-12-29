# Rscript verification/external/check_55i.R
# Original 12-significant-digit exports. Allow 5.1e-12 relative plus
# 1e-9 for differences of means and normalized dyad weights. The audit
# residual is a subtraction of two summaries assembled in different
# orders. Require the worst outcome exactly and 2e-11 on its value.
source("verification/core/compare.R")
root <- "55_regulatory/audit"
old <- "../reviews/match_audit"
keys <- list(reproduction=c("screen","sex","model","arm"),
    assignments=c("test","arm","screen","sex"),support=c("test","arm","screen","sex"),
    effects=c("test","arm","measure"))
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,".tsv")
  x <- read_tsv(file.path(root,file))
  y <- read_tsv(file.path(old,file))
  fields <- keys[[tag]]
  stopifnot(!anyDuplicated(x[fields]),!anyDuplicated(y[fields]))
  num <- setdiff(names(y),c(fields,"checks","worst","adult_batch","dyads","windows","cells"))
  ev[[tag]] <- compare_tables(x,y,tag,fields,num,if (tag=="reproduction") 2e-11 else 1e-9,5.1e-12)
  if (tag=="effects") {
    x[num] <- lapply(x[num],sign)
    y[num] <- lapply(y[num],sign)
    ev$signs <- compare_tables(x,y,"directions",fields)
  }
}
save_comparison(do.call(rbind,ev),"verification/external/55i.tsv")
