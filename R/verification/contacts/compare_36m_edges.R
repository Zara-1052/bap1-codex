source("verification/contacts/architecture.R")
native <- fread(file.path(tables36,"edge_digests.tsv"))
source <- rbindlist(lapply(c("near","ultra","trans"), function(channel) {
    fread(file.path("verification/contacts", paste0("36m_source_", channel, ".tsv")))
}))
stopifnot(nrow(native) == nrow(source), nrow(native) == 177L)
all <- cbind(native, source_sha = source$sha256)
all[, equal := sha256 == source_sha]
print(all[, .(vectors = .N, values = sum(n), identical = sum(equal)), by = channel])
write_precise(all, "verification/contacts/36m_edge_checks.tsv")
write_comparisons(list(check_columns(native, source, "all source vectors")), "36m_edge_digests.tsv")
