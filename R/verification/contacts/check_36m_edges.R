# The original contact profiles were stored as single precision before
# aggregation. Compare all 177 regenerated vectors before any product.
# Independent source copies are read-only except for private TMPDIR.
source("verification/contacts/architecture.R")
source("shared/formats.R")
reticulate::source_python("verification/contacts/edge_replay.py")
channels <- c("near","ultra","trans")
requested <- Sys.getenv("ARCHIVE_EDGE_CHANNELS", "")
if (nzchar(requested)) channels <- strsplit(requested, ",", fixed = TRUE)[[1]]
for (channel in channels) {
    x <- source_edges("../investigations/architecture", "/data2/codex/work", channel)
    cat("Saved", channel, sum(x$n), "source edge scores as digests\n")
    write_precise(x, file.path("verification/contacts", paste0("36m_source_",channel,".tsv")))
}
