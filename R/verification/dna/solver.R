# Rscript verification/dna/solver.R
# Resolve the seven near-zero peak estimates without relaxing wald.R.
# The historical sign count compares the sign of the *adjusted log odds*
# to the sign of the *unadjusted fraction difference* at all estimable loci.
source("verification/core/compare.R")
folder <- "08_pool_models/historical"
reference <- "../investigations/assay_model/results"
solver <- read_tsv(file.path(folder, "solver_signs.tsv.gz"))
counts <- read_tsv("07_regional_counts/historical/P12_peaks_counts.tsv.gz")
ids <- read_tsv("07_regional_counts/tables/P12_samples.tsv")$sample_id
output <- list()
for (added in 0:1) {
  prefix <- if (added) "P12_peaks_published" else "P12_peaks"
  old <- read_tsv(file.path(reference, paste0(prefix, "_wald.tsv.gz")))
  summary <- read_tsv(file.path(reference, paste0(prefix, "_dispersion.tsv")))
  current <- read_tsv(file.path(folder, paste0(prefix, "_wald.tsv.gz")))
  v <- solver[solver$addition == added, ]
  stopifnot(identical(old$source_idx, v$source_idx), identical(v$mark, old$mark),
            identical(is.na(v$beta_historical), is.na(old$beta)),
            all(sign(v$beta_historical[old$ok]) == sign(old$beta[old$ok])))
  for (mark in c("mc", "hmc")) {
    a <- v[v$mark == mark, ]
    effect <- current$delta[current$mark == mark]
    selection <- summary[summary$mark == mark & summary$design == "genotype", ]
    m <- as.matrix(counts[paste0(ids, "_", mark)])
    n <- as.matrix(counts[paste0(ids, "_total_c")])
    filters <- list(all = rep(TRUE, nrow(counts)),
      both_states_10 = rowSums(m >= 10 & n - m >= 10) == 8,
      lt50 = counts$num_contexts < 50, `50to199` = counts$num_contexts >= 50 & counts$num_contexts <= 199,
      `200to999` = counts$num_contexts >= 200 & counts$num_contexts <= 999, ge1000 = counts$num_contexts >= 1000)
    for (group in unique(counts$Annotation)) filters[[group]] <- counts$Annotation == group
    for (group in selection$context) {
      mask <- filters[[group]]
      output[[paste(added,mark,group)]] <- data.frame(addition = added, mark, group,
        original = selection$disagree_direction[selection$context == group],
        replay = sum(mask & sign(a$beta_historical) != sign(effect), na.rm = TRUE),
        native = sum(mask & sign(a$beta_R) != sign(effect), na.rm = TRUE),
        altered_calls = sum(mask & a$sign_diff & a$q_fixed < .05, na.rm = TRUE))
    }
  }
}
records <- do.call(rbind, output)
print(records)
data.table::fwrite(records, "verification/dna/solver.tsv", sep = "\t")
stopifnot(all(records$original == records$replay), all(records$altered_calls == 0))
