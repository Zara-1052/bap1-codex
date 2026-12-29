# Rscript verification/contacts/check_66g2.R
# Require exact stored features before fitting any models that can split
# at a tied predictor. Normalize nullable logical representation explicitly.
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
prior <- "/data2/codex/work/retained/noncg/features"
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste0("chr",1:19,collapse = ",")), ",", fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX", "")
checks <- list()
for (ch in targets) {
    x <- typed_features(read_parquet(feature_path(ch)))
    y <- typed_features(read_parquet(file.path(prior,paste0(ch,".parquet"))))
    if (!setequal(names(x),names(y))) { print(setdiff(union(names(x),names(y)),intersect(names(x),names(y))))
                                      stop("Column mismatch in ",ch) }
    stopifnot(identical(as.numeric(x$row), as.numeric(y$row)), !anyDuplicated(x$row))
    checks[[ch]] <- check_columns(x, y, ch)
    cat(ch, "positions and features checked\n")
    rm(x, y)
    invisible(gc(FALSE))
}
write_comparisons(checks,paste0("66g2",tag,".tsv"))
