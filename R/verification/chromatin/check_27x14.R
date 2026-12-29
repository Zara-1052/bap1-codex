# Rscript verification/chromatin/check_27x14.R
# Guard the full 14-file analysis after adding the earlier plan. Keep the
# original R outputs intact. Run all five sections in an isolated copy
# with only the required source inputs, then compare each rebuilt file.
library(data.table)
setDTthreads(1L)
private <- Sys.getenv("TMPDIR")
if (!nzchar(private)) stop("Set TMPDIR to private storage")
trial <- tempfile("full_ev_", tmpdir = private)
dir.create(trial)
project <- getwd()
programs <- list.files("27_esc", pattern = "^section_27[ijklm]_", full.names = TRUE)
helpers <- c("shared/precision.R", "shared/formats.R", "29_polycomb/chromosome_draws.R",
             "29_polycomb/overlap_weights.R", file.path("27_esc", c("esc_panels.R", "esc_assignments.R",
             "esc_effects.R", "window_features.R")))
root <- "27_esc/tables"
inputs <- c(file.path(root, c("sources/empty_vector.tsv", "sources/conway_pairs.tsv", "counts/conway_ev_qc.tsv",
                              "sampling/conway_ev_trim.tsv")),
            unlist(lapply(c("species/full", "counts/full", "regions"), function(folder)
              list.files(file.path(root, folder), pattern = "[.]rds$", full.names = TRUE))))
for (path in c(programs, helpers, inputs)) {
  dest <- file.path(trial, path)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(path, dest)) stop("Cannot stage ", path)
}
stopifnot(length(programs) == 5L)
cat(length(inputs), "files staged. Running the default EV analysis.\n")
run_saved <- function() {
  setwd(trial)
  on.exit(setwd(project))
  Sys.unsetenv("BAP1_CONWAY_COVERAGE")
  for (path in programs) {
    cat("Checking", path, "\n")
    status <- system2(file.path(R.home("bin"), "Rscript"), path)
    if (status != 0L) stop(path, " exited ", status)
  }
}
run_saved()
tables <- unlist(lapply(c("calibration", "selection", "effects", "arms", "telomeres"),
                        function(name) list.files(file.path(root, name), full.names = TRUE)))
sha <- function(path) digest::digest(file = path, algo = "sha256")
results <- data.table(file = tables, before = vapply(tables, sha, ""),
                      after = vapply(file.path(trial, tables), sha, ""))
results[, exact := before == after]
fwrite(results, "verification/chromatin/fields/27x14_unchanged.tsv", sep = "\t")
print(results[, .N, by = exact])
if (!all(results$exact)) {
  print(results[exact == FALSE, file])
  stop("Check the differing 14-file products")
}
