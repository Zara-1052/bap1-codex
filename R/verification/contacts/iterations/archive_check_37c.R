# Rscript verification/contacts/check_37c.R
# Verify all 25 kb pixels and weights against the retained cooler. Header
# timestamps and per-file hashes can differ when rerunning the converter.
source("verification/contacts/compare.R")
source("32_promoters/cooler.R")
tables <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
samples <- fread(file.path(ref, "lab25.tsv"))
samples[, id := paste(age, sample, sep = "_")]
complete <- as.integer(Sys.getenv("HIC_25_CHECK", as.character(nrow(samples))))
checks <- list()
compare_map <- function(fresh, prior, tag) {
    a <- open_cooler(fresh)
    b <- open_cooler(prior)
    on.exit({ a$close(); b$close() })
    current <- cooler_index(a, 25000L)
    archived <- cooler_index(b, 25000L)
    stopifnot(identical(current, archived))
    for (key in c("bins/chrom", "bins/start", "bins/end")) {
        stopifnot(all(cooler_values(a[[key]]) == cooler_values(b[[key]])))
    }
    n <- tail(current$first_pixel, 1L)
    for (k in c("pixels/bin1_id", "pixels/bin2_id", "pixels/count")) {
        for (i in seq(0L, n - 1L, by = 5000000L)) {
            end <- min(n, i + 5000000L)
            x <- cooler_values(a[[k]], i, end)
            y <- cooler_values(b[[k]], i, end)
            if (any(x != y)) stop(tag, " at ", k, " pixel ", i + which(x != y)[1] - 1)
        }
    }
    cat(tag, n, "identical raw pixels\n")
    d <- check_columns(data.table(ice = cooler_values(a[["bins/GW_ICE"]])),
                       data.table(ice = cooler_values(b[["bins/GW_ICE"]])), tag, relative = 1e-10)
    n_pixels <- n
    raw <- copy(d)
    raw[, c("field", "n", "missing", "max_abs", "different", "rel_tol") :=
        list("pixel_tuples", n_pixels, 0L, 0, 0L, 0)]
    rbind(d, raw)
}
for (i in seq_len(complete)) {
    r <- samples[i]
    fresh <- file.path(tables, "lab25", paste0(r$id, ".cool"))
    stopifnot(digest::digest(file = r$path, algo = "sha256") == r$sha256)
    checks[[r$id]] <- compare_map(fresh, r$path, r$id)
}
if (complete == nrow(samples)) {
    actual <- fread(file.path(tables, "lab25.tsv"))
    adult <- fread(file.path(tables, "independent_25kb.tsv"))
    joined <- merge(actual, adult, by = c("age", "sample"), all.x = TRUE)
    for (file in list.files(ref, "^lab25.*\\.tsv$")) {
        if (grepl("_support|_sources|_depth", file)) next
        old <- fread(file.path(ref, file))
        if (!"agree_pixels" %in% names(old)) next
        selected <- joined[old, on = c("age", "sample"), nomatch = 0]
        checks[[file]] <- check_columns(selected, old, file, keys = c("age", "sample"),
              fields = c("source", "source_bytes", "total", "agree_pixels", "common_bins", "centered_abs_p99"),
              exact = c("source_bytes", "total", "agree_pixels", "common_bins"), tolerance = 1e-14)
    }
}
write_comparisons(checks, paste0("37c_", complete, ".tsv"))
