# Rscript verification/chromatin/check_20c.R from research/R
# Exact library, route, pair and quality counts, digests and medians are
# required. Counts preceding alignment are reconstructed from supplied QC.
source("verification/chromatin/compare_tables.R")
library(jsonlite)
results <- "../investigations/fragments/results"
records <- lapply(Sys.glob(file.path(results, "SRR*_complete.json")), fromJSON)
archived <- rbindlist(lapply(records, function(k) {
  data.table(run = k$accession, sample = k$label, route = k$source, raw_pairs = k$raw_pairs,
             all_pairs = k$all_pairs, proper = k$proper, sex_x = k$sex_x, sex_y = k$sex_y,
             disagree_tlen = k$disagree_tlen, autosomes = k$autosomes, mapq30 = k$mapq30,
             median_length = k$median_length, sha256 = k$sha256, n_chunks = nrow(k$chunks))
}))
depth <- fread("20_fragments/tables/public_depth.tsv")
compare_tables("20c_realigned", depth[, names(archived), with = FALSE], archived, "run")
print(depth[, .(rows = .N, total_autosomal = sum(as.numeric(autosomes))), by = route])
