# Compare every chromosome-pair product, intercept and column label.
# Relative tolerance allows the source TSV's %.11g summaries, including
# large count totals. The unrounded per-edge floats are checked by
# independent source replay and binary comparison in check_36m_edges.R.
source("verification/contacts/architecture.R")
source("shared/formats.R")
checks <- list(diagnostics = verify_architecture("edge_qc.tsv", absolute = 1e-12,
                                      exact = c("n","iter")))
for (method in c("raw","balanced")) for (channel in c("near","ultra","trans")) {
    name <- paste("gram",channel,method,sep="_")
    prior <- read_npz(file.path(original36, paste0(name, ".npz")))
    current <- readRDS(file.path(tables36, paste0(name, ".rds")))
    stopifnot(identical(dim(prior$gram),dim(current$gram)), identical(prior$labels,current$labels),
              all(prior$keys == current$keys))
    checks[[name]] <- check_columns(list(value = c(current$gram)), list(value = c(prior$gram)),
              name, tolerance = 1e-9, relative = 1e-12)
}
write_comparisons(checks, "36m2.tsv")
