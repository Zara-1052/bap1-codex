# Rscript verification/external/check_68nt0304.R
# Check all designs, weights and joint responses. Sums of products
# permit 1e-8 absolute and 5e-12 relative for centering and BLAS order.
# The reported associations and correlations used 10-digit precision.
source("verification/external/nano_products.R")
source("68_tissues/shared_assays.R")
a <- readRDS(file.path(tissue_tables,"ace_moments.rds"))
b <- read_npz(file.path(nano_reference,"ace_moments.npz"))
stopifnot(identical(b$columns,colnames(a$products[[1]]$cov)))
ev <- list(compare_nano(tissue_tables,"ace_index.tsv",c("chrom","group","cutoff","method","split")))
for (field in names(a$products[[1]])) {
  ev[[field]] <- product_comparison(lapply(a$products,"[[",field),b[[field]],field,a$index)
}
# The original array index is in the source order. Require exact
# agreement also without sorting, including number of strong sites.
ev$ordered <- compare_tables(file.path(tissue_tables,"ace_index.tsv"),file.path(nano_reference,"ace_index.tsv"),"order")
stopifnot(all(vapply(a$products,function(x) x$sums[2],0)==b$sums[,2]))
keys <- c("group","cutoff","method")
ev$slopes <- compare_nano(tissue_tables,"ace_comparison.tsv.gz",c(keys,"estimand","sample","channel"),
         interval_fields,2e-9,5.1e-10)
ev$corr <- compare_nano(tissue_tables,"ace_correlation.tsv",c(keys,"a","b","measure"),
         interval_fields,1e-10,5.1e-10)
save_comparison(dplyr::bind_rows(ev),"verification/external/68nt0304.tsv")
