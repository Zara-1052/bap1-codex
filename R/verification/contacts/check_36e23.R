# Preserve all individual measurements, denominators, expression decisions,
# directions, column identities and both interval types.
source("verification/contacts/architecture.R")
checks <- lapply(c("genes.tsv.gz","omics_tracks.tsv","omics_values.tsv.gz","omics_effects.tsv",
                   "omics_projections.tsv","examples.tsv"), verify_architecture)
overlap <- fread(file.path(tables36, "switches_remeasured.tsv"))
initial <- readLines("../investigations/architecture/logs/omics_summaries_run_examples.log")
record <- strsplit(grep("^RNA ", initial, value = TRUE)[1], " ")[[1L]]
g <- fread(file.path(tables36, "genes.tsv.gz"))
stopifnot(nrow(overlap) == as.integer(record[2]), sum(g$abundant) == as.integer(record[5]),
          max(overlap$max_abs_error) < 1e-6)
write_comparisons(checks, "36e23.tsv")
