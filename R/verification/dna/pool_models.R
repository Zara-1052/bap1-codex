# Rscript verification/dna/pool_models.R
source("verification/core/compare.R")
data.table::setDTthreads(1)
new <- "08_pool_models/historical"
early <- "../investigations/assay_model/results"
adult <- "../investigations/counts/results"
# Same R, edgeR and limma releases. Require exact eligibility, signs of
# calls and decisions. Permit 1e-9 absolute plus 1e-10 relative for the
# saved numerical fits after reading the count exports in a fresh R session.
# Record all sign differences separately, including near-zero estimates.
summaries <- details <- decisions <- list()
check_fit <- function(file, ref) {
  z <- read_tsv(file.path(new, file))
  b <- read_tsv(file.path(ref, file))
  keys <- c("source_idx", "method", "mark")
  stopifnot(!anyDuplicated(z[keys]), nrow(z) == nrow(b), all(vapply(keys, function(k)
    identical(z[[k]], b[[k]]), TRUE)))
  continuous <- setdiff(names(z), keys)
  metrics <- compare_tables(z, b, file, numeric_fields = continuous, atol = 1e-9, rtol = 1e-10)
  field <- intersect(c("estimate","beta"), names(z))
  changes <- data.frame(file, rows = nrow(z),
    sign = sum(sign(z[[field]]) != sign(b[[field]]), na.rm = TRUE),
    called_sign = sum((b$q < .05 | z$q < .05) & sign(z[[field]]) != sign(b[[field]]), na.rm = TRUE),
    p05 = sum((z$p < .05) != (b$p < .05)), q05 = sum((z$q < .05) != (b$q < .05)),
    estimable = sum(is.finite(z[[field]]) != is.finite(b[[field]])))
  print(changes)
  list(fields = metrics, decisions = changes)
}
for (file in list.files(new, pattern = "_summary.tsv$")) {
  summaries[[file]] <- compare_tables(file.path(new, file), file.path(early, file), file)
}
for (file in list.files(new, pattern = "_models.tsv.gz$")) {
  ref <- if (grepl("_sex", file)) adult else early
  check <- check_fit(file, ref)
  details[[file]] <- check$fields
  decisions[[file]] <- check$decisions
}
all_decisions <- do.call(rbind, decisions)
data.table::fwrite(all_decisions, "verification/dna/pool_decisions.tsv", sep = "\t")
stopifnot(nrow(all_decisions) == 10L, length(summaries) == 6L)
save_comparison(do.call(rbind, c(summaries, details)), "verification/dna/pool_models.tsv")
stopifnot(!any(all_decisions$p05), !any(all_decisions$q05),
          !any(all_decisions$called_sign), !any(all_decisions$estimable))
