# Rscript verification/contacts/check_66e3.R
# The full core arrays should be bit-identical. Allow only the ten- or
# twelve-place text exchange on the smaller annotation copy.
source("verification/contacts/compare.R")
source("66_noncg/pilot_measurements.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
d <- readRDS(file.path(out, "pilot_core_selected.rds"))
y <- as.data.table(read_parquet("/data2/codex/work/retained/noncg/pilot_core.parquet"))
tests <- list(
  check_columns(d, y, "focused gene and peak rows", fields = setdiff(names(y), c("Fold","FDR"))),
  check_columns(d, y, "rounded annotation", fields = c("Fold","FDR"), relative = 5.01e-12))
file <- reticulate::import("h5py", convert = FALSE)$File(file.path(prior,"pilot_core.h5"), "r")
stopifnot(all(unlist(reticulate::py_to_r(file$attrs[["contexts"]])) == context_names),
          all(unlist(reticulate::py_to_r(file$attrs[["track_names"]])) == pilot_tracks))
rows <- read_region_matrix(file,"row")
actual <- read_pilot_core()
for (field in c("n","m")) {
    expected <- read_region_matrix(file, field)
    stopifnot(identical(dim(expected),dim(actual[[field]])), length(rows) == dim(expected)[1L],
              all(rows == seq_along(rows) - 1L))
    for (j in seq_along(pilot_tracks)) {
        a <- as.data.table(actual[[field]][,j,])
        b <- as.data.table(expected[,j,])
        setnames(b,context_names)
        tests[[paste(field,j)]] <- check_columns(a,b,paste(field,pilot_tracks[j]))
    }
    rm(expected)
}
file$close()
write_comparisons(tests,"66e3.tsv")
