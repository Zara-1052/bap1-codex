# Rscript verification/contacts/check_37no.R
# Unweighted and stratum-weighted means have a 1e-9 absolute bound.
# For independent Newton fits, check normalized individual weights within
# 1e-10 + 1e-8 relative. Weighted outcomes must agree within 1e-8 +
# 1e-9 relative, allowing for normalization and nonlinear propagation.
# Test all support, assignment, allocation, interval and direction decisions.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
checks <- list()
keys <- list(strength_libraries = c("panel", "subset", "track"),
             strength_effects = c("panel", "subset", "method", "mark", "age"),
             midpoint_support = c("panel", "adjustment", "strength", "activity", "direction"),
             midpoint_libraries = c("panel", "adjustment", "strength", "contrast", "method", "mark", "track"),
             midpoint_effects = c("panel", "adjustment", "strength", "contrast", "method", "mark", "age"))
counts <- c("n1", "n0", "n", "n_ctrl", "n_mut", "n_perm", "p_perm", "supported", "direction")
for (name in names(keys)) {
    file <- paste0(name, ".tsv.gz")
    a <- fread(file.path(out, file), na.strings = "NA")
    b <- fread(file.path(ref, file), na.strings = "NA")
    if ("delta" %in% names(a)) {
        for (m in list(a, b)) m[, c("direction", "lower", "upper", "nominal") := .(sign(delta), sign(lo), sign(hi), p < .05)]
    }
    weighted <- startsWith(name, "midpoint")
    checks[[name]] <- check_columns(a, b, name, keys = keys[[name]], exact = counts,
                   tolerance = if (weighted) 1e-8 else 1e-9, relative = if (weighted) 1e-9 else 1e-10)
}
a <- readRDS(file.path(out, "lineage_curve_weights.rds"))
b <- as.data.table(read_parquet(file.path(ref, "lineage_curve_weights.parquet")))
checks$weights <- check_columns(a, b, "curve weights", keys = c("adjustment", "strength", "activity", "direction", "source_index"),
                              exact = counts, tolerance = 1e-10, relative = 1e-8)
checks$positive <- check_columns(data.table(positive = a$weight > 0), data.table(positive = b$weight > 0), "positive weights")
write_comparisons(checks, "37no.tsv")
