# Rscript verification/contacts/check_66k2.R
# Exact membership counts, widths, metadata and dimensions. Allow 1e-8
# absolute + 1e-12 relative on crossproducts over up to 200,000 segments
# with independent BLAS reduction and log2 evaluation orders.
source("verification/contacts/compare.R")
source("shared/formats.R")
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste0("chr",1:19,collapse = ",")),",",fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
prior <- "../investigations/noncg/results/intratile_moments"
checks <- list()
for (ch in targets) {
    x <- readRDS(file.path("66_noncg/motifs",paste0(ch,".rds")))
    y <- read_npz(file.path(prior,paste0(ch,".npz")))
    records <- fread(file.path(prior,paste0(ch,".tsv")))
    checks[[ch]] <- check_columns(x$records,records,ch,"key")
    stopifnot(setequal(names(x$matrices),names(y)))
    results <- rbindlist(lapply(names(y),function(name) {
        a <- x$matrices[[name]]
        b <- y[[name]]
        stopifnot(identical(dim(a),dim(b)),all(is.finite(a)),all(is.finite(b)))
        d <- abs(a-b)
        at <- which.max(d)
        data.table(stage = ch,field = name,n = length(a),missing = 0L,abs_tol = 1e-8,rel_tol = 1e-12,
             max_abs = max(d),different = sum(d>0),failures = sum(d > 1e-8 + 1e-12*abs(b)),row = at,
             record = paste(rownames(a)[row(a)[at]],colnames(a)[col(a)[at]],sep = "|"))
    }))
    checks[[paste(ch,"matrices")]] <- results
}
write_comparisons(checks,paste0("66k2",tag,".tsv"))
