# Rscript verification/contacts/check_37l.R
# Predeclare the %.10g archival boundary and arithmetic tolerances.
# A sign count, cohort or observed allocation decision is always exact.
source("verification/contacts/compare.R")
reference <- "../investigations/nuclear/results"
out <- "37_nuclear/tables"
checks <- list()
keys <- list(locus_effects.tsv.gz = c("panel", "source_index"), locus_summary.tsv = c("group", "measurement"),
             phenotype_libraries.tsv.gz = c("track", "mark", "panel"),
             phenotype_effects.tsv.gz = c("group1", "group0", "mark", "age", "method"))
integer_names <- c("n", "n1", "n0", "positive", "negative", "nref", "ncg", "start", "end",
                   "n_ctrl", "n_mut", "n_perm", "p_perm")
for (file in names(keys)) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(reference, file))
    if (file == "locus_effects.tsv.gz") {
        for (name in grep("^(P12|P13|adult|early)_", names(a), value = TRUE)) {
            stopifnot(identical(sign(a[[name]]), sign(b[[name]])))
        }
    }
    if (file == "phenotype_effects.tsv.gz") {
        for (x in list(a, b)) x[, c("direction", "lower", "upper", "nominal") := .(sign(delta), sign(lo), sign(hi), p < .05)]
    }
    # Chromatin means crossed the original %.10g file prior to testing.
    # Ratios and limits should agree within 1e-9 plus 5e-10 relative.
    checks[[file]] <- check_columns(a, b, file, keys = keys[[file]], exact = integer_names,
                                    tolerance = 1e-9, relative = 5e-10)
}
log <- readLines("../logs/nuclear_phenotypes.log")
archived <- fread(text = paste(sub("^H3K27ac track agreement ", "",
                   grep("^H3K27ac track agreement ", log, value = TRUE)), collapse = "\n"),
                  header = FALSE, col.names = c("offset", "n", "rho", "same_sign"))
checks$public <- check_columns(fread(file.path(out, "public_logfc.tsv")), archived, "selected tracks",
                               tolerance = 1e-12, exact = c("offset", "n", "same_sign"))
write_comparisons(checks, "37l.tsv")
