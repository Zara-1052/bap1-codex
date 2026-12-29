# Rscript verification/contacts/check_37q.R
# All library identities, coordinates, strand spacing and counts are discrete.
source("verification/contacts/compare.R")
source("shared/formats.R")
current <- "37_nuclear/tables"
prior <- "../investigations/nuclear/results"
checks <- list()
for (file in c("frank_h3k27ac_runs.tsv", "frank_realignments.tsv", "frank_valid_reads.tsv", "frank_strand_spacing.tsv")) {
    a <- fread(file.path(current, file), na.strings = c("", "NA"))
    b <- fread(file.path(prior, file), na.strings = c("", "NA"))
    checks[[file]] <- check_columns(a, b, file, fields = setdiff(names(b), "output"))
}
current_depth <- fread(file.path(current, "frank_valid_reads.tsv"))
former <- fread(file.path(prior, "frank_valid_reads.tsv"))
for (i in seq_len(nrow(former))) {
    id <- former$accession[i]
    path <- file.path(current, "frank_reads", paste0(id, "_counts.rds"))
    ref <- file.path("/data2/codex/work/retained/nuclear/single", paste0(id, "_counts.parquet"))
    stopifnot(digest::digest(file = path, algo = "sha256") == current_depth$output[i],
              digest::digest(file = ref, algo = "sha256") == former$output[i])
    a <- readRDS(path)
    b <- read_parquet(ref)
    stopifnot(!anyDuplicated(a, by = c("panel", "source_index")))
    checks[[id]] <- check_columns(a, b, id)
}
write_comparisons(checks, "37q.tsv")
