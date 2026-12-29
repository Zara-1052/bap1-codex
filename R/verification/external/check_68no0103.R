# Rscript verification/external/check_68no0103.R
# Exact support and sample keys. Non-count omissions were serialized
# to 12 significant digits and final summaries to 10. Allow 5e-10 near
# zero on omissions, 3e-9 after averaging and genomic jackknife.
source("verification/external/nano_compare.R")
source("68_orientation/match_words.R")
data.table::setDTthreads(1L)
file <- "balance_omissions.tsv.gz"
keys <- c("panel","sample","split","method","arm","omit")
tab <- read_tsv(file.path(orientation_tables,file))
counts <- c("base_n","overlap_n","matched","strata","motifs",
          grep("(_n|_motifs)$",names(tab),value=TRUE))
counts <- unique(counts)
ev <- list()
ev$panel <- compare_nano(orientation_tables,file,keys,setdiff(names(tab),c(keys,counts)),5e-10,5.1e-12)
summary_keys <- c("panel","method","sample","arm","metric")
summary_fields <- c("value","lo","hi","split_min","split_max")
file <- "orientation_balance.tsv.gz"
for (version in c("final","initial")) {
  a <- if (version=="final") orientation_tables else "68_orientation/historical"
  b <- if (version=="final") nano_reference else "verification/external/iterations/68/earlier"
  now <- read_tsv(file.path(a,file))
  prior <- read_tsv(file.path(b,file))
  ev[[version]] <- compare_tables(now,prior,version,summary_keys,summary_fields,3e-9,5.1e-10)
  cols <- c(summary_keys,"value","split_min","split_max")
  ev[[paste0(version,"_counts")]] <- compare_tables(now[now$metric %in% counts,cols],
          prior[prior$metric %in% counts,cols],paste0(version,"_counts"),summary_keys)
}
save_comparison(dplyr::bind_rows(ev),"verification/external/68no0103.tsv")
