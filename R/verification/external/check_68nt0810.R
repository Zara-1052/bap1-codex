# Rscript verification/external/check_68nt0810.R
# Identity for site counts, endpoint bands and cutoff decisions.
# Stored cross-products can differ by 1e-8 for cancellation and
# 5e-12 relative for summation order. Ten-digit reports allow 5.1e-10
# relative plus 2e-9 points at zero for omitted and balanced models.
source("verification/external/nano_products.R")
source("68_tissues/endpoint_effects.R")
x <- readRDS(file.path(tissue_tables,"endpoint_moments.rds"))
z <- read_npz(file.path(nano_reference,"endpoint_moments.npz"))
stopifnot(identical(z$arms,endpoint_arms),identical(z$features,endpoint_features),
          identical(z$measures,endpoint_responses),identical(z$states,endpoint_states))
for (j in seq_len(nrow(x$index))) stopifnot(all(z$values[j,,,1:2]==x$values[[j]][,,1:2]))
ev <- list(compare_tables(file.path(tissue_tables,"endpoint_index.tsv"),
               file.path(nano_reference,"endpoint_index.tsv"),"endpoint index"),
        product_comparison(x$values,z$values,"endpoint",x$index),
        compare_nano(tissue_tables,"endpoint_support.tsv",c("tissue","width","split","reference","arm"),
              "effective",1e-9,5.1e-10),
        compare_nano(tissue_tables,"endpoint_bins.tsv.gz",c("tissue","arm","kind","lower","metric"),
              interval_fields,2e-9,5.1e-10),
        compare_nano(tissue_tables,"endpoint_matches.tsv.gz",
              c("tissue","width","kind","reference","arm","metric"),interval_fields,2e-9,5.1e-10),
        compare_nano(tissue_tables,"endpoint_key.tsv",c("tissue","kind","reference","metric"),
              interval_fields,2e-9,5.1e-10))
save_comparison(dplyr::bind_rows(ev),"verification/external/68nt0810.tsv")
