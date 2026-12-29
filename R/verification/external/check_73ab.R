# Rscript verification/external/check_73ab.R
# Check every coordinate, event, count and missing window exactly.
# Raw totals are sums of binary calls or residuals against single
# precision tracks. Allow 2e-11 in sums and percentage-point changes
# for accumulation order and re-reading the intermediate decimal files.
source("verification/core/compare.R")
source("73_prefix_comparisons/prefix_rates.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/73"
rows <- list()
regions <- prefix_windows()
fields <- c("group","window","chrom","start","end")
rows$windows <- compare_tables(regions[fields],read_parquet(file.path(replay,"windows.parquet")),
                                "windows",fields)
totals <- read_tsv(file.path(prefix_tables,"raw_by_chrom.tsv.gz"))
for (assay in prefix_labels) {
  hits <- prefix_membership(assay)
  rows_expected <- read_parquet(file.path(replay,paste0(assay,".parquet")))
  row <- rep(seq_along(hits$events),lengths(hits$events))
  obs <- data.frame(event=unlist(hits$events,use.names=FALSE)-1L,
               group=hits$lookup$group[row],window=hits$lookup$window[row])
  rows[[assay]] <- compare_tables(obs,rows_expected,paste(assay,"events in order"))
  rows[[paste(assay,"means")]] <- compare_tables(totals[totals$assay==assay, ],
        file.path(old,paste0(assay,"_by_chrom.tsv.gz")),paste(assay,"chromosome counts"),
        c("group","window","chrom","assay","method"),"total",2e-11)
}
values <- read_tsv(file.path(prefix_tables,"raw_contrasts.tsv.gz"))
reference <- read_tsv(file.path(old,"raw_contrasts.tsv.gz"))
keys <- c("group","window","term","method")
rows$all <- compare_tables(values,reference,"prefix contrasts",keys,c("mean","lo","hi"),2e-11)
signs <- function(x) {
  x[c("mean","lo","hi")] <- lapply(x[c("mean","lo","hi")],sign)
  x
}
rows$signs <- compare_tables(signs(values),signs(reference),"directions and intervals",keys)
save_comparison(do.call(rbind,rows),"verification/external/73ab.tsv")
