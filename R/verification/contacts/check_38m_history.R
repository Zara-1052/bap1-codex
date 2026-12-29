# Rscript verification/contacts/check_38m_history.R
# Recover earlier archived results and locate the first failed assertions.
# Use the same tolerances as the completed 38m comparison. Keep the 1e-7
# molecular consistency rule intact when comparing rounded and direct data.
source("38_gene_contacts/review_changes.R")
source("verification/contacts/compare.R")
prior <- "../reviews/synthesis_gene_check"
out <- gene_table_dir
reviewed <- fread(file.path(out, "mirror_test.tsv"))
initial <- fread(file.path(prior, "logs/initial/mirror_test.tsv"))
checks <- list()
checks$initial <- check_columns(reviewed[!startsWith(model, "before_")], initial,
    "earlier mirror estimates", c("metric", "split", "model"), tolerance = 1e-10, relative = 5.01e-12, exact = "n")
cat("The later analysis added", nrow(reviewed) - nrow(initial), "models before conditioning on adult DNA.\n")

# The count-only mask and intersection differ. Summarize actual losses and
# attempt the old first-chromosome assertion before applying the joint mask.
support <- fread(file.path(out, "support.tsv"))
print(colSums(support[, .(old_only, new_only, joint)]))
stopifnot(support$joint[1] + support$new_only[1] != support$joint[1])
span <- readRDS(file.path(out, "reviewed_spans.rds"))
directory <- "../investigations/discordance"
old_path <- file.path(directory, "logs/before_denominators/composition.tsv")
log <- fread(file.path(prior, "logs/initial/decomposition_raw_inputs.tsv"))
expected <- log[path == "investigations/discordance/results/composition.tsv", sha256]
stopifnot(digest::digest(old_path, file = TRUE, algo = "sha256") == expected)
earlier <- fread(old_path)
later <- fread(file.path(directory, "results/composition.tsv"))
stopifnot(identical(earlier[, !"before"], later[, !"before"]))
denominators <- list()
adult_ids <- fread(file.path(out, "libraries.tsv"))[stage == "adult", sample_id]
for (type in c("genes", "peaks")) {
    x <- span[[type]][eligible == TRUE & clear == TRUE]
    methyl <- as.matrix(x[, paste0(adult_ids, "_mc"), with = FALSE])
    hydroxy <- as.matrix(x[, paste0(adult_ids, "_hmc"), with = FALSE])
    defined <- rowSums(methyl + hydroxy > 0) == 8
    records <- earlier[unit == type & group == "all_clean"]
    stopifnot(all(records$before == sum(defined)), all(records$n == sum(defined)),
              all(later[unit == type & group == "all_clean", before] == nrow(x)))
    denominators[[type]] <- data.table(unit = type, old_before = sum(defined), corrected_before = nrow(x),
        old_after = sum(defined), corrected_after = sum(defined), changed_rows = nrow(records))
}
print(rbindlist(denominators))
fwrite(rbindlist(denominators), "verification/contacts/38m_original_denominators.tsv", sep = "\t")

# Reconstruct both signs of the molecular discrepancy at the precision
# boundary. Compare it again after returning to integer calls.
old <- readRDS(file.path(out, "mirror_regions.rds"))
new <- readRDS(file.path(out, "direct_mirror.rds"))
records <- list()
for (arm in c("anchor", "same", "neighbor")) {
    a <- paired_fields(old, paste0(arm, "_"), 8L)
    b <- paired_fields(new, paste0(arm, "_"), 8L)
    excess <- a$M + a$H - a$T
    exact <- b$M + b$H - b$T
    stopifnot(max(exact) <= 1e-7)
    idx <- which(excess > 1e-7, arr.ind = TRUE)
    if (nrow(idx)) {
        records[[arm]] <- data.table(arm, peak = old$peak[idx[, 1]], offset = idx[, 2] + 7L,
            before = excess[idx], after = exact[idx], original_T = a$T[idx], integer_T = b$T[idx])
    }
}
inconsistent <- rbindlist(records)
stopifnot(nrow(inconsistent) > 0)
print(inconsistent[which.max(before)])
write_precise(inconsistent, "verification/contacts/38m_float32_inequality.tsv")
# Exercise the two logged data-frame failures directly on real inputs.
# Only their offending expressions survive, not the full failed programs.
python <- Sys.getenv("RETICULATE_PYTHON")
trials <- list(
    sample = c("import pandas as pd", "x=pd.read_csv('../investigations/cohorts/results/deep_EM_evoC.tsv',sep='\\t')",
        "pools=x.groupby(['condition','sex','batch','sample','em_sample']).size().reset_index(name='mice')",
        "assert pools.sample.is_unique"),
    numeric = c("import numpy as np, pandas as pd",
        "p=pd.read_table('../investigations/discordance/logs/before_denominators/composition.tsv')",
        "x=p.iloc[0][['mean','F1','F2','M1','M2']].to_numpy()",
        "np.testing.assert_allclose(x.astype(float),x,atol=1e-8,rtol=1e-9)"))
for (id in names(trials)) {
    text <- paste(trials[[id]], collapse = "\n")
    lines <- suppressWarnings(system2(python, c("-B", "-c", shQuote(text)), stdout = TRUE, stderr = TRUE))
    print(tail(lines, 2))
    message <- if (id == "sample") "has no attribute 'is_unique'" else "ufunc 'isfinite' not supported"
    stopifnot(attr(lines, "status") == 1L, any(grepl(message, lines, fixed = TRUE)))
}
write_comparisons(checks, "38m_initial_estimates.tsv")
