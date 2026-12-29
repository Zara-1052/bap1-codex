# Rscript verification/core/libraries.R
source("verification/core/compare.R")
qc <- readRDS("01_measurements/tables/library_qc.rds")
# CSV decimal parsing and float serialization can differ in the last few
# digits. All integer-valued measures and all identity fields must be exact.
mixed <- names(qc)[vapply(qc, function(x) is.numeric(x) && any(x != trunc(x), na.rm = TRUE), TRUE)]
checks <- rbind(
  compare_tables(qc, "../manifests/evoc_samples.tsv", "evoc_samples",
                 numeric_fields = mixed, atol = 3e-15, rtol = 3e-15),
  compare_tables("01_measurements/tables/cpg_sources.tsv", "../results/core/cpg_sources.tsv", "cpg_files"),
  compare_tables("02_chromatin_signals/tables/chromatin_tracks.tsv", "../manifests/chromatin_tracks.tsv", "tracks"),
  compare_tables("02_chromatin_signals/tables/reference_identity.tsv", "../results/core/reference_identity.tsv", "references"))
hash <- read_tsv("02_chromatin_signals/tables/track_hashes.tsv")
original <- unique(read_tsv("../results/core/tracks_qc.tsv")[c("track", "sha256")])
checks <- rbind(checks, compare_tables(hash, original, "track_checksums"))
save_comparison(checks, "verification/core/libraries.tsv")
