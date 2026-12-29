# Rscript verification/contacts/check_32g.R
# Check all fields and overlaps, retaining genomic order and the original
# pooling precision. Allow 1e-12 + 1e-13 relative for numeric sums.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "32_promoters/tables"
prior <- "/data2/codex/work/retained/contacts"
checks <- list()
for (table in c("annotated_genes", "bins")) {
    x <- readRDS(file.path(out, paste0(table, ".rds")))
    y <- read_parquet(file.path(prior, paste0(table, ".parquet")))
    checks[[table]] <- check_columns(x, y, table, tolerance = 1e-12, relative = 1e-13,
       exact = c("start","end","bin","b25","tbin","tss","length","adjacent_tss_count",grep("_n$", names(y), value = TRUE)))
}
annotation <- fread("../investigations/contacts/results/annotation_files.tsv")
annotation[, measured := vapply(path, function(p) digest::digest(file = p, algo = "sha256"), "")]
stopifnot(all(annotation$sha256 == annotation$measured))
fwrite(annotation, "verification/contacts/32g_sources.tsv", sep = "\t")
write_comparisons(checks, "32g.tsv")
