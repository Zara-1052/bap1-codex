# Rscript verification/contacts/check_37d.R
# Check all source identities, normalizations and masks. The support
# table is reported as floating-point sums of fractional bins in bp.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
records <- fread(file.path(out, "public_maps.tsv"))
checks <- list()
for (i in seq_len(nrow(records))) {
    id <- records$sample[i]
    map <- jsonlite::fromJSON(file.path(ref, paste0(id, "_25000.json")))
    source <- jsonlite::fromJSON(file.path(ref, paste0(id, "_source.json")))
    stopifnot(source$sha256 == map$input, id == source$label, id == map$label)
    prior <- data.table(sample = id, name = source$file, source = source$source,
                         resolution = map$resolution, records = map$records, total = map$total,
                         bins = paste(map$bins, collapse = "|"), size = map$size, sha256 = map$sha256)
    checks[[id]] <- check_columns(records[i], prior, id)
}
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES", "lab100,public_unmasked,public_extended,public_common,lab25"),
                    ",", fixed = TRUE)[[1]]
for (study in studies) {
    for (suffix in c("sources", "coverage", "support")) {
        file <- paste0(study, "_", suffix, ".tsv")
        if (!file.exists(file.path(ref, file))) next
        b <- fread(file.path(ref, file), integer64 = "character")
        a <- fread(file.path(out, file))
        if (suffix == "sources") {
            if (study == "lab25") {
                # 37c independently validates the changed size, header
                # timestamp and byte stream of each new 25 kb file.
                b[, file := basename(file)]
                a[, file := basename(file)]
                b[, c("mtime_ns", "size") := NULL]
            } else {
                os <- reticulate::import("os", convert = FALSE)
                python <- reticulate::import_builtins(convert = FALSE)
                a[, mtime_ns := vapply(file, function(path) reticulate::py_to_r(python$str(os$stat(path)$st_mtime_ns)), "")]
            }
        }
        # The counts and interval union are integers, with small double
        # summation differences when expressed as fractions of a bin.
        stopifnot(all(vapply(intersect(c("bp", "measured_bp", "valid_bp"), names(b)),
                              function(k) all(round(a[[k]]) == round(b[[k]])), TRUE)))
        checks[[file]] <- check_columns(a, b, file, tolerance = 1e-5,
               exact = setdiff(names(b), c("bp", "measured_bp", "valid_bp")))
    }
}
write_comparisons(checks, paste0("37d_", studies[1], ".tsv"))
