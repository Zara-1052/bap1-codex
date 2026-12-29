# Rscript verification/external/check_56sa04.R
# The bins, labels and dyad counts must agree. All unweighted
# support totals are integers or halves. Reweighted sums allow
# 1e-10 absolute plus 2e-12 relative for long sums of products.
source("verification/core/compare.R")
source("56_strand_audit/strand_groups.R")
ref <- "../reviews/strand_audit/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/strand_audit")
components <- read_tsv(file.path(strand_tables,"components.tsv"))
ev <- list(compare_tables(file.path(strand_tables,"selection.tsv"),file.path(ref,"selection.tsv"),
            "selection",c("pair","group","chrom"),c("mass","adult_mean","gc"),1e-10,2e-12),
           compare_tables(components,file.path(ref,"components.tsv"),"components",c("pair","group"),
                  names(components)[-(1:2)],1e-10,2e-12))
for (chr in autosomes) {
  a <- readRDS(word_totals(chr))
  b <- read_npz(file.path(cache,paste0(chr,".agg.npz")))
  stopifnot(setequal(names(a),setdiff(names(b),"columns")))
  for (panel in names(a)) {
    x <- a[[panel]]
    y <- t(b[[panel]])
    colnames(y) <- b$columns
    stopifnot(identical(colnames(x),colnames(y)))
    actual <- colnames(x)
    discrete <- if (endsWith(panel,"matched")) character() else
             grep("(diff|total|10|01)$",actual,invert=TRUE,value=TRUE)
    ev[[paste(chr,panel)]] <- compare_tables(as.data.frame(x),as.data.frame(y),
                  paste(chr,panel),numeric_fields=setdiff(actual,discrete),atol=1e-10,rtol=2e-12)
  }
}
save_comparison(dplyr::bind_rows(ev),"verification/external/56sa04.tsv")
