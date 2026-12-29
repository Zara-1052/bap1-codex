# Check every eligible and excluded bin. Percentile cutoffs require
# identical membership. The review TSV preserves double precision.
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
source <- "../reviews/synthesis_contacts"
grid <- readRDS(file.path(out, "grid.rds"))
reference <- fread(file.path(source, "data/grid.tsv.gz"))
tests <- list()
tests$windows <- check_columns(grid, reference, "all windows", tolerance = 2e-14,
            exact = c("start","end"))
tests$reopened <- check_columns(fread(file.path(out, "grid.tsv.gz")), reference, "reopened grid",
            tolerance = 2e-14, exact = c("start","end"))
tests$hox <- check_columns(fread(file.path(out, "hox.tsv")),
             fread(file.path(source, "checks/hox.tsv")), "Hox windows")
tests$controls <- check_columns(fread(file.path(out, "chromatin.tsv")),
             fread(file.path(source, "checks/chromatin.tsv")), "160 direct BigWig checks", tolerance = 1e-12)
pairs <- fread(file.path(source, "results/support.tsv"))
tests$support <- check_columns(fread(file.path(out, "support.tsv")), pairs, "all opportunities")
tests$initial <- check_columns(fread(file.path(out, "initial_panel_support.tsv")),
             pairs[panel != "hub_joint"], "initial panel names")
files <- fread(file.path(source, "checks/map_sources.tsv"))
files[, live := vapply(path, function(path) digest::digest(file = path, algo = "sha256"), "")]
write_precise(files, "verification/contacts/39g_source_hashes.tsv")
tests$hashes <- check_columns(list(sha = files$live), list(sha = files$sha256), "historical source hashes")
write_comparisons(tests, "39g.tsv")
