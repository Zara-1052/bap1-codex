# All 1,140 original source-block totals and every compact array entry.
# The synthetic position checks exercise the conditional, unexecuted
# native conversion separately from actual archived measurements.
source("verification/contacts/architecture.R")
source("shared/formats.R")
source("36_architecture/chd4_pixels.R")
grid <- readRDS(file.path(tables36, "grid.rds"))
tests <- list(sources = verify_architecture("chd4_manifest.tsv", absolute = 0, relative = 0))
for (id in fread(file.path(tables36, "chd4_samples_source.tsv"))$sample) {
    old <- read_npy(file.path("/data2/codex/work/retained/architecture",paste0(id, ".npy")))
    new <- readRDS(file.path(tables36, "chd4", paste0(id, ".rds")))
    tests[[id]] <- check_columns(list(count = new), list(count = old), id)
}
pixels <- data.table(x = c(0,500000,1000000), y = c(500000,1000000,1000000), count = c(11L,17L,2L))
selected <- centered_block(pixels, "chr1","chr1",grid)
stopifnot(identical(selected$keys, c(1L,2L)), identical(selected$counts,c(11L,19L)))
write_comparisons(tests, "36k1.tsv")
