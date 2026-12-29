# Rscript verification/external/check_68nt0507.R
# Original per-chromosome support, full ordered tissue designs,
# then all levels, slopes and contrasts including nonreplications.
# Use exact site counts. Sums of products allow 1e-8 for cancellation
# plus 5e-12 relative. The reports used 10 significant digits.
source("verification/external/nano_products.R")
source("68_tissues/paired_tissues.R")
records <- readRDS(file.path(tissue_tables,"cortex_moments.rds"))
archive <- read_npz(file.path(nano_reference,"cortex_moments.npz"))
stopifnot(identical(archive$pred,tissue_predictors),identical(archive$channels,tissue_names))
lines <- grep("^chr[0-9]+ Li-covered sites ",readLines("../investigations/nanopore/logs/cortex.log"),value=TRUE)
calls <- read.table(text=lines,stringsAsFactors=FALSE)
reference <- data.frame(chrom=calls$V1,covered=calls$V4,eligible=calls$V7)
keys <- c("version","kind","group")
ev <- list(compare_nano(tissue_tables,"li_inputs.tsv","gsm"),
  compare_tables(file.path(tissue_tables,"li_windows.tsv"),reference,"Li windows","chrom"),
  compare_tables(file.path(tissue_tables,"cortex_index.tsv.gz"),file.path(nano_reference,"cortex_index.tsv.gz"),"index"),
  compare_nano(tissue_tables,"cortex_support.tsv",c(keys,"split")),
  product_comparison(records$products,archive$values,"cortex",records$index),
  compare_nano(tissue_tables,"cortex.tsv.gz",c(keys,"estimate","measure"),interval_fields,2e-9,5.1e-10),
  compare_nano(tissue_tables,"cortex_contrasts.tsv",c(keys,"estimate","measure"),interval_fields,2e-9,5.1e-10))
save_comparison(dplyr::bind_rows(ev),"verification/external/68nt0507.tsv")
