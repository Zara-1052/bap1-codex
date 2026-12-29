# Rscript verification/dna/wald.R
source("verification/core/compare.R")
new <- "08_pool_models/historical"
early <- "../investigations/assay_model/results"
adult <- "../investigations/counts/results"
data.table::setDTthreads(1)
# Compare discrete decisions without tolerance. Original Wald files have
# 10 to 13 significant digits. One Newton step stops at 1e-9, and the
# independent optimizer check allowed 1e-7 absolute and 5e-5 relative.
# For translated arrays use tighter 1e-8 absolute and 1e-8 relative.
# Report every sign change to distinguish a boundary calculation from
# a substantive change. Summaries of p or q below .05 remain exact.
checks <- decisions <- list()
audit_fit <- function(file, ref) {
  a <- read_tsv(file.path(new, file))
  b <- read_tsv(file.path(ref, file))
  stopifnot(all(a$source_idx == b$source_idx), all(a$mark == b$mark))
  continuous <- names(a)[vapply(a, is.double, TRUE)]
  fields <- compare_tables(a, b, file, numeric_fields = setdiff(continuous, c("source_idx","ncg")),
                           atol = 1e-8, rtol = 1e-8)
  decisions <- do.call(rbind, lapply(grep("^q_", names(a), value = TRUE), function(mode) {
    old <- b[[mode]] < .05
    now <- a[[mode]] < .05
    data.frame(file, mode, n = nrow(a), changed = sum(old != now),
      sign = sum(sign(a$beta) != sign(b$beta), na.rm = TRUE),
      sign_called = sum((old | now) & sign(a$beta) != sign(b$beta), na.rm = TRUE))
  }))
  list(fields = fields, decisions = decisions)
}
for (file in list.files(new, pattern = "wald.*[.]tsv[.]gz$")) {
  result <- audit_fit(file, if (startsWith(file, "P12")) early else adult)
  checks[[file]] <- result$fields
  decisions[[file]] <- result$decisions
}
for (file in list.files(new, pattern = "dispersion[.]tsv$")) {
  checks[[file]] <- compare_tables(file.path(new, file), file.path(early, file), file,
   c("mark","design","context"), c("median_phi","phi90","phi95","median_depth","mean_delta"), 1e-8, 1e-8)
}
checks$summary <- compare_tables("08_pool_models/tables/wald_comparison.tsv",
    file.path(adult, "wald_comparison.tsv"), "adult_wald", c("unit","mark","design"),
    c("max_abs_z_error","median_abs_z_error","median_phi","median_phi_large"), 1e-8, 1e-8)
decision <- do.call(rbind, decisions)
print(decision)
data.table::fwrite(decision, "verification/dna/wald_decisions.tsv", sep = "\t")
save_comparison(do.call(rbind, checks), "verification/dna/wald.tsv")
stopifnot(all(decision$changed == 0), all(decision$sign_called == 0), nrow(decision) == 15)
