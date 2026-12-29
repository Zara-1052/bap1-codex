# Rscript verification/contacts/check_32h.R
# Eligibility, scale and all coordinates exact. Allow 1e-12 for
# recomputed ICE multipliers and the historical 10-digit median export.
source("verification/contacts/compare.R")
source("shared/formats.R")
root <- "32_promoters/tables"
observed <- fread(file.path(root, "coverage_5kb.tsv"))
checks <- list()
for (tp in c("adult","P13")) for (scheme in c("raw","vc","ice")) {
    tag <- paste(tp, scheme, sep = "_")
    a <- readRDS(file.path(root, "contacts", paste0(tag, "_weights.rds")))
    b <- read_parquet(file.path("/data2/codex/work/retained/contacts/promoter_contacts", paste0(tag, "_weights.parquet")))
    checks[[tag]] <- check_columns(a, b, tag, exact = c("start", grep("_scaled$", names(b), value = TRUE)),
                                  tolerance = 1e-12, relative = 1e-11)
    prior <- fread(file.path("../investigations/contacts/results", paste0("coverage_", tag, ".tsv")))
    checks[[paste(tag, "qc")]] <- check_columns(observed[age == tp & method == scheme], prior, paste(tag, "qc"),
                         keys = "sample", exact = c("n_autosomes", "n_valid_library"), tolerance = 1e-13, relative = 5e-10)
}
write_comparisons(checks, "32h.tsv")
