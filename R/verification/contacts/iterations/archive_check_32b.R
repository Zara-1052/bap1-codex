# Rscript verification/contacts/check_32b.R
# Compare every stored cis diagonal, coverage group and sample by its
# mm10 index. Counts, coordinates and all map metadata must be exact.
source("shared/formats.R")
source("verification/contacts/compare.R")
folder <- "32_promoters/tables"
maps <- file.path(folder, "maps")
reference <- "../investigations/contacts/results"
retained <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "retained/contacts/maps")
depth <- fread(file.path(folder, "map_depth.tsv"))
checks <- list(check_columns(depth, fread(file.path(reference, "map_depth.tsv")), "map totals", c("age", "sample")))
diagonals <- list()
for (prefix in paste(depth$age, depth$sample, sep = "_")) {
    fresh <- readRDS(file.path(maps, paste0(prefix, "_coverage.rds")))
    saved <- as.data.table(read_parquet(file.path(retained, paste0(prefix, "_coverage.parquet"))))
    checks[[prefix]] <- check_columns(fresh, saved, paste(prefix, "marginal counts"))
    for (ch in paste0("chr", 1:19)) {
        label <- paste0(prefix, "_", ch)
        a <- readRDS(file.path(maps, paste0(label, ".rds")))
        b <- read_npy(file.path(retained, paste0(label, ".npy")))
        stopifnot(identical(dim(a), dim(b)))
        mismatch <- sum(a != b)
        if (mismatch) print(which(a != b, arr.ind = TRUE)[1, ])
        diagonals[[label]] <- data.table(library = prefix, chrom = ch, bins = nrow(a),
            offsets = ncol(a), pixels = length(a), mismatch, max_abs = max(abs(a - b)))
    }
    cat(prefix, "all 19 chromosomes read\n")
}
band <- rbindlist(diagonals)
fwrite(band, "verification/contacts/32b_pixels.tsv", sep = "\t")
cat("Verified", sum(as.numeric(band$pixels)), "elements of the short diagonals\n")
stopifnot(!any(band$mismatch))
write_comparisons(checks, "32b_map_depth.tsv")
