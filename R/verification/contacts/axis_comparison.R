# Shared verification of held-out estimates, keeping the archived
# ten-digit format distinct from numerical rounding of fitted values.
source("verification/contacts/compare.R")
axis_prior <- "../investigations/contacts/results"
axis_tables <- "34_regional/tables"
axis_retained <- "/data2/codex/work/retained/contacts"
# Preserve all signs of effects and interval endpoints as discrete fields.
# As in 32n, 1e-9 absolute covers solving training crossproducts in double
# precision. The 5e-10 relative part is the 10 significant digit export.
check_axis_table <- function(file, keys, exact = character(), tolerance = 1e-9, relative = 5e-10,
                             folder = axis_tables, signs = c("delta_q2","p025","p975")) {
    left <- fread(file.path(folder, file))
    right <- fread(file.path(axis_prior, file))
    for (label in intersect(signs, names(right))) {
        for (tab in list(left, right)) tab[, (paste0(label, "_direction")) := sign(get(label))]
    }
    strict <- c("n","bins","n_bins","chrom_better","chrom_total","df","block_bp","bp","n_abs_ge","n_abs_ge_of_20",
                "permutations","positive","pairs",grep("_direction$", names(right), value = TRUE), exact)
    check_columns(left, right, file, keys, tolerance = tolerance, relative = relative, exact = strict)
}
