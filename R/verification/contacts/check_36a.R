# Re-read the archived arrays only here. The complete upper triangles must
# match element by element, including every zero and every balanced weight.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "36_architecture/tables"
original <- "../investigations/architecture/results"
retained <- "/data2/codex/work/retained/architecture"
ids <- fread(file.path(out, "libraries.tsv"))$id
which_maps <- strsplit(Sys.getenv("HIC_MB_MAPS", ""), ",", fixed = TRUE)[[1]]
if (!length(which_maps)) which_maps <- ids
evidence <- depths <- list()
for (id in which_maps) {
    measurements <- readRDS(file.path(out, "maps", paste0(id, ".rds")))
    reference <- read_npz(file.path(retained, paste0(id, ".npz")))
    evidence[[id]] <- check_columns(measurements[c("raw","balanced")], reference, id)
    depths[[id]] <- measurements$summary
}
expected <- fread(file.path(original, "lab_depth.tsv"))
evidence[["depth"]] <- check_columns(rbindlist(depths), expected[match(which_maps, sample)], "depth",
    exact = c("all","cis","aut_cis","aut_10mb","aut_lt10kb","major"), tolerance = 5.1e-12)
if (setequal(which_maps, ids)) {
    evidence[["export"]] <- check_columns(fread(file.path(out, "lab_depth.tsv")),
        rbindlist(depths)[match(ids, sample)], "depth export", tolerance = 1e-16)
}
write_comparisons(evidence, paste0("36a", Sys.getenv("CHECK_SUFFIX"), ".tsv"))
