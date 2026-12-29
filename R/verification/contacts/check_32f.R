# Rscript verification/contacts/check_32f.R
# Exact QC, IDs and overlap masks. The RNA and activity inputs are
# continuous. Allow 1e-13 + 1e-13 relative for Excel and mean reductions.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "32_promoters/tables"
old <- "../investigations/contacts/results"
prior <- "/data2/codex/work/retained/contacts"
checks <- list()
for (name in c("rna_adult","rna_P13","genes","elements","transcript_windows")) {
    x <- readRDS(file.path(out, paste0(name, ".rds")))
    y <- read_parquet(file.path(prior, paste0(name, ".parquet")))
    checks[[name]] <- check_columns(x, y, name,
         exact = c("start","end","tss","length","tbin","mid","ebin","n_intervals"),
         tolerance = 1e-13, relative = 1e-13)
}
for (file in c("gene_flow.tsv", "promoter_cohort.tsv.gz")) {
    checks[[file]] <- check_columns(fread(file.path(out, file)), fread(file.path(old, file)),
                         file, tolerance = 1e-13, relative = 5e-10, exact = c("start","end","n","tss"))
}
source_files <- fread(file.path(old, "gene_element_files.tsv"))
source_files[, available := file.exists(path)]
source_files[, now := vapply(path, function(f) if (file.exists(f)) digest::digest(file = f, algo = "sha256") else "", "")]
source_files[, equal := sha256 == now]
fwrite(source_files, "verification/contacts/32f_sources.tsv", sep = "\t")
print(source_files[equal == FALSE, .(path, available)])
write_comparisons(checks, "32f.tsv")
