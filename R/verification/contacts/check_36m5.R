source("verification/contacts/architecture.R")
tests <- lapply(c("alternatives.tsv","alternative_coefs.tsv"), verify_architecture)
first <- fread(file.path(tables36, "score_alternatives.tsv"))
full <- fread(file.path(tables36, "alternatives.tsv"))
tests$first <- check_columns(first, full[measure == "scores"], "earlier score-only pass")
coefficients <- fread(file.path(tables36, "alternative_coefs.tsv"))
expected <- fread(file.path(original36, "alternative_coefs.tsv"))
constrained <- coefficients$model %in% c("younger","older","non_granule","younger_plus_non")
tests$constraints <- check_columns(list(active = coefficients$coefficient[constrained] > 1e-12),
        list(active = expected$coefficient[constrained] > 1e-12), "nonnegative active set")
folds <- fread(file.path(tables36, "alternative_folds.tsv.gz"))
gain <- folds[, .(cv = 1 - sum(prediction_error)/sum(training_mean_error)), by = .(measure, contrast, model)]
tests$rebuild <- check_columns(gain, full, "all nineteen omissions",
                  fields = names(gain), tolerance = 1e-12)
write_comparisons(tests, "36m5.tsv")
