# Rscript verification/external/check_68nb09.R
# All count and pair-sign decisions exact. Weighted measurements
# allow 5.1e-12 relative at the 12-digit chromosome export and 5.1e-10
# at the final export, with 1e-9 near zero for summation differences.
source("verification/external/nano_compare.R")
source("68_response/response_pairs.R")
keys <- c("sample","spec","group")
file <- "response_pairs_chrom.tsv.gz"
fields <- setdiff(names(read_tsv(file.path(response_tables,file))),
                    c(keys,"chrom","split",pair_support))
checks <- list(compare_nano(response_tables,file,c(keys,"chrom","split"),fields,1e-9,5.1e-12),
        compare_nano(response_tables,"response_pair_counts.tsv",c(keys,"split")),
        compare_nano(response_tables,"response_pairs.tsv.gz",c(keys,"unit","metric"),
                 interval_fields,1e-9,5.1e-10))
save_comparison(dplyr::bind_rows(checks),"verification/external/68nb09.tsv")
