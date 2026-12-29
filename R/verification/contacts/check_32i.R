# Rscript verification/contacts/check_32i.R
# The stored single-precision arrays should be bit-identical in observed
# finite entries with matching missingness and dimensions. The 10-digit
# expected curves allow half their last digit plus roundoff.
source("verification/contacts/compare.R")
source("32_promoters/promoter_profiles.R")
root <- "32_promoters/tables"
directory <- file.path(root, "contacts")
source("verification/contacts/rebuilt_references.R")
maps <- reference_directory(32)
program <- "verification/contacts/reference_promoter.py"
cat(program,digest::digest(file=program,algo="sha256"),"\n")
native <- reticulate::import_from_path("reference_promoter",dirname(program),convert=FALSE)
reports <- list()
genes <- readRDS(file.path(root, "annotated_genes.rds"))
np <- reticulate::import("numpy", convert = FALSE)
chromosomes <- paste0("chr", 1:19)
requested <- Sys.getenv("HIC_PROMOTER_CHROMS", "")
if (nzchar(requested)) chromosomes <- strsplit(requested, ",", fixed = TRUE)[[1L]]
checks <- rows <- list()
for (age in c("adult", "P13")) for (method in c("raw","vc","ice")) {
    tag <- paste(age, method, sep = "_")
    measured <- rbindlist(lapply(chromosomes, function(ch) {
        readRDS(file.path(directory, "profiles", paste0(age, "_", ch, "_checks.rds")))$expected
    }))
    method_name <- method
    selected <- measured[method == method_name]
    original <- fread(file.path("../investigations/contacts/results", paste0("expected_", tag, ".tsv.gz")))
    checks[[tag]] <- check_columns(selected, original[chrom %in% chromosomes], tag,
            keys = c("age","sample","chrom","distance_bp"), exact = "n_valid", tolerance = 1e-14, relative = 5e-10)
    # Keep the native pair in memory. Check the stored matrix width and
    # original row order even when every tested entry is missing.
    pair <- native$profiles(maps,age,method)
    for (width in c(1L, 3L)) {
        ref <- pair[[as.integer((width-1L)/2L)]]
        id <- paste0(tag, "_", width, ".npy")
        info <- reticulate::py_to_r(native$signature(ref))
        reports[[id]] <- data.table(file=id,bytes=info$bytes,sha256=info$sha256)
        for (ch in chromosomes) {
            i <- which(genes$chrom == ch)
            actual <- read_promoter_profiles(directory, age, method, width, ch)
            gold <- array_from_file(np$take(ref, np$array(as.integer(i - 1L)), axis = 0L))
            stopifnot(identical(dim(actual), dim(gold)), identical(dimnames(actual)[[1L]], genes$name[i]),
                      identical(dimnames(actual)[[2L]], as.character(contact_offsets)),
                      identical(dimnames(actual)[[3L]], contact_samples))
            different <- sum(is.na(actual) != is.na(gold))
            invalid <- which(actual != gold)
            maximum <- if (length(invalid)) max(abs(actual[invalid] - gold[invalid])) else 0
            if (length(invalid)) {
                k <- arrayInd(invalid[1], dim(actual))
                print(data.table(age, method, width, ch, gene = genes$name[i[k[1]]], offset = contact_offsets[k[2]],
                                 sample = contact_samples[k[3]], observed = actual[invalid[1]], prior = gold[invalid[1]]))
            }
            rows[[paste(tag, width, ch)]] <- data.table(age, method, width, chrom = ch,
                entries = length(actual), missing = sum(is.na(actual)), different_missing = different,
                unequal = length(invalid), max_abs = maximum)
        }
    }
    rm(ref,pair)
    gc()
    cat("Checked", tag, length(chromosomes), "chromosomes\n")
}
records <- rbindlist(rows)
index <- rbindlist(reports)
sizes <- fread("../investigations/contacts/results/retained.tsv")
stopifnot(all(index$bytes==sizes$bytes[match(paste0("promoter_contacts/",index$file),sizes$relative_path)]))
write_precise(index,"verification/contacts/rebuilt/32i_reference_files.tsv")
suffix <- if (nzchar(requested)) paste0("_", chromosomes[1]) else ""
write_precise(records, file.path("verification/contacts/rebuilt", paste0("32i_values", suffix, ".tsv")))
print(records[, .(entries = sum(entries), missing = sum(missing), masks = sum(different_missing),
                  unequal = sum(unequal), largest = max(max_abs)), by = .(age, method, width)])
write_comparisons(checks, paste0("rebuilt/32i_expectation", suffix, ".tsv"))
stopifnot(all(records$different_missing == 0), all(records$unequal == 0))
