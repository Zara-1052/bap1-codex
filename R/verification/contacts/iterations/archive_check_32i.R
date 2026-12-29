# Rscript verification/contacts/check_32i.R
# The stored single-precision arrays should be bit-identical in observed
# finite entries with matching missingness and dimensions. The 10-digit
# expected curves allow half their last digit plus roundoff.
source("verification/contacts/compare.R")
source("32_promoters/promoter_profiles.R")
root <- "32_promoters/tables"
directory <- file.path(root, "contacts")
prior <- "/data2/codex/work/retained/contacts/promoter_contacts"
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
    for (width in c(1L, 3L)) {
        ref <- np$load(file.path(prior, paste0(tag, "_", width, ".npy")), allow_pickle = FALSE, mmap_mode = "r")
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
    cat("Checked", tag, length(chromosomes), "chromosomes\n")
}
records <- rbindlist(rows)
suffix <- if (nzchar(requested)) paste0("_", chromosomes[1]) else ""
write_precise(records, file.path("verification/contacts", paste0("32i_values", suffix, ".tsv")))
print(records[, .(entries = sum(entries), missing = sum(missing), masks = sum(different_missing),
                  unequal = sum(unequal), largest = max(max_abs)), by = .(age, method, width)])
write_comparisons(checks, paste0("32i_expectation", suffix, ".tsv"))
stopifnot(all(records$different_missing == 0), all(records$unequal == 0))
