# Rscript verification/contacts/check_37e.R
# Compare each bin and chromosome pair in original order, including zero
# counts, and every coordinate. Matrix multiplication may associate sums
# differently. Use 1e-9 absolute plus 1e-11 relative for weighted sums.
source("verification/contacts/compare.R")
source("shared/formats.R")
tables <- "37_nuclear/tables"
source("verification/contacts/rebuilt_references.R")
prior <- reference_directory(37)
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES", "lab100,public_unmasked,public_extended,public_common,lab25"),
                    ",", fixed = TRUE)[[1]]
only <- strsplit(Sys.getenv("HIC_NUCLEAR_SAMPLES", ""), ",", fixed = TRUE)[[1L]]
checks <- list()
for (study in studies) {
    grid <- readRDS(file.path(tables, paste0(study, "_grid.rds")))
    labels <- if (length(only)) only else grid$sources$sample
    for (sample in labels) {
        tag <- paste(study, sample, sep = "/")
        current <- file.path(tables, "network", tag)
        old <- file.path(prior, tag)
        a <- jsonlite::fromJSON(paste0(current, ".json"))
        b <- jsonlite::fromJSON(paste0(old, ".json"))
        for (pair in list(c(current, ".rds", a$bins_sha), c(current, "_blocks.rds", a$blocks_sha),
                          c(old, ".parquet", b$bins_sha), c(old, ".npz", b$blocks_sha))) {
            stopifnot(digest::digest(file = paste0(pair[1], pair[2]), algo = "sha256") == pair[3])
        }
        checks[[paste0(tag, " depth")]] <- check_columns(as.data.table(a$details), as.data.table(b$details),
                                   paste0(tag, " depth"), relative = 1e-11,
                                   exact = setdiff(names(b$details), "valid_trans_balanced"))
        bins <- readRDS(paste0(current, ".rds"))
        reference <- as.data.table(read_parquet(paste0(old, ".parquet")))
        stopifnot(identical(names(bins), names(reference)), !anyDuplicated(bins, by = c("chrom", "start", "end")))
        integer_fields <- c("start", "end", colnames(grid$fraction), "raw_observed_all",
                            paste0("raw_cis_", c("near", "mid", "far", "long")))
        checks[[tag]] <- check_columns(bins, reference, tag, tolerance = 1e-9, relative = 1e-11, exact = integer_fields)
        blocks <- readRDS(paste0(current, "_blocks.rds"))
        gold <- read_npz(paste0(old, ".npz"))
        stopifnot(identical(blocks$chrom, gold$chrom), identical(blocks$names, gold$names))
        for (field in c("raw", "balanced", "size")) {
            stage <- paste(tag, field, "block")
            x <- blocks[[field]]
            y <- gold[[field]]
            stopifnot(identical(dim(x), dim(y)))
            if (field == "raw") stopifnot(all(x[, , 14L, 14L] == y[, , 14L, 14L]))
            checks[[stage]] <- check_columns(data.table(value = as.vector(x)), data.table(value = as.vector(y)),
                                             stage, tolerance = 1e-9, relative = 1e-11)
        }
        cat("Checked", tag, nrow(bins), "bins and every chromosome block\n")
    }
}
suffix <- paste(c(studies[1], if (length(only)) only[1]), collapse = "_")
write_comparisons(checks, paste0("rebuilt/37e_", suffix, ".tsv"))
