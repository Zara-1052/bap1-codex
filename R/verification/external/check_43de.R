# Rscript verification/external/check_43de.R
# Compare signed weights for each original site and the actual change in
# each pool. The Newton gradient criterion is 1e-9 per site. Allow 1e-11
# absolute on normalized weights and 2e-9 on fitted outcomes or balance.
# ESS sums reciprocal squares over large sets, so allow 2e-11 relative too.
source("verification/external/estimates.R")
source("shared/formats.R")
tables <- "43_specificity/tables"
ref <- "../investigations/specificity/results"
key <- c("case","reference","model","train_batch")
w <- readRDS(file.path(tables,"overlap_weights.rds"))
legacy <- read_parquet(file.path(ref,"overlap_weights.parquet"))
values <- setdiff(names(w),c("row","chrom","center"))
checks <- list(weights=compare_tables(w,legacy,"weights",numeric_fields=values,atol=1e-11))
# Positive weights denote cases, negative weights references. Zero can
# indicate exclusion or an exactly saturated fitted probability.
categories <- function(d) as.data.frame(lapply(d[values],sign))
checks$signs <- compare_tables(categories(w),categories(legacy),"weight_signs")
keys <- list(effects = c(key,"outcome"),libraries=c(key,"outcome","pair"),
             support=key,balance=c(key,"feature"))
for (name in names(keys)) {
  file <- paste0("overlap_",name, if (name %in% c("libraries","balance")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  continuous <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("train_batch","n_case","n_reference",
                                                            "n_covariates","pairs","pair"))
  if (name=="effects") {
    x$direction <- sign(x$difference)
    y$direction <- sign(y$difference)
    x$crosses_zero <- x$chr025 * x$chr975 <= 0
    y$crosses_zero <- y$chr025 * y$chr975 <= 0
  }
  checks[[name]] <- compare_estimates(x,y,name,keys[[name]],continuous,atol=2e-9,rtol=2e-11)
}
save_comparison(do.call(rbind,checks),"verification/external/43de.tsv")
