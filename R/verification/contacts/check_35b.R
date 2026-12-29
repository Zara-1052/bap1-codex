# Rscript verification/contacts/check_35b.R
# Test every entry including the 0 used at unavailable translated
# directions. Compare all counts, positions and values at full precision.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("35_partners/equal_distances.R")
out <- "35_partners/tables/mirror"
selected <- strsplit(Sys.getenv("MIRROR_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
checks <- list()
pd <- reticulate::import("pandas",convert = FALSE)
coords <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet"),c(position_fields,"ncg")))[ncg >= 10]
for (tag in selected) {
    a <- readRDS(file.path(out,paste0(tag,".rds")))
    prior <- pd$read_parquet(file.path(restored,paste0("mirror_",tag,".parquet")),use_threads = FALSE)
    stopifnot(all(array_from_file(prior$index$to_numpy()) == seq_len(nrow(coords)) - 1L))
    b <- as.data.table(reticulate::py_to_r(prior))
    checks[[paste(tag,"row order")]] <- check_columns(a,coords,paste(tag,"row order"),fields = position_fields)
    checks[[tag]] <- check_columns(a,b,tag)
    cat(tag,nrow(a),ncol(b),"measurements\n")
}
suffix <- if (length(selected) == nrow(panels)) "" else paste0("_",selected[1L])
write_comparisons(checks,paste0("rebuilt/35b",suffix,".tsv"))
