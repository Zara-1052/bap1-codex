# Reproduce every assignment from the source qcut implementation, using
# only its recorded values and independent support calculations.
source("verification/contacts/architecture.R")
source("shared/decimal_input.R")
checks <- lapply(c("range_plot_values.tsv.gz","range_deciles.tsv","decile_effects.tsv"), verify_architecture)
members <- fread(file.path(tables36, "decile_membership.tsv.gz"))
pd <- reticulate::import("pandas", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
range <- tsv_decimal(file.path(original36, "public_u10_near.tsv.gz"))
x <- range$B56 - range$B14
y <- fread(file.path(original36, "range_plot_values.tsv.gz"))
counts <- fread(file.path(original36, "site_counts.tsv"))
all <- counts$n_common >= 100L
supports <- list(range = is.finite(y$range_interaction), hmc = is.finite(y$hmc_interaction),
        all = all, except_chr10 = all & y$chrom != "chr10", high_support = all & counts$n_common >= 5000,
        trim_extremes = all & abs(y$hmc_interaction) < 3)
for (name in names(supports)) {
    ok <- supports[[name]]
    labels <- rep(NA_integer_, length(x))
    labels[ok] <- array_from_file(pd$qcut(np$array(x[ok]), 10L, labels = FALSE)) + 1L
    checks[[name]] <- check_columns(list(decile = members[[name]]), list(decile = labels), name)
}
write_comparisons(checks, "36l6.tsv")
