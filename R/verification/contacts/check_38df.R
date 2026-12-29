# Rscript verification/contacts/check_38df.R
# Counts, inclusion, matching, labels and order must be identical.
# Across local signal means and log2 measurements, 1e-11 absolute + 1e-12
# relative allows summation method and input text serialization. The log2
# fold changes imported from an independent DESeq2 fit are checked separately.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
checks <- list()
for (panel in c("states", "external", "rna_5kb", "scale_input", "secondary")) {
    d <- readRDS(file.path(out, paste0(panel, ".rds")))
    original <- read_parquet(file.path(ref, paste0(panel, ".parquet")))
    stopifnot(identical(names(d), names(original)))
    exact <- c("gene", "start", "bin_count", "cc", "RNA_c", "RNA_total")
    if (panel == "rna_5kb") exact <- names(original)
    checks[[panel]] <- check_columns(d, original, paste(panel, "in order"), fields = setdiff(names(d), "ar_lfc"),
        tolerance = 1e-11, relative = 1e-12, exact = exact)
    if (panel == "states") {
        checks$lfc <- check_columns(d, original, "adult DESeq2 log2 FC",
            keys = c("chrom", "start", "gene"), fields = "ar_lfc", tolerance = 1e-8)
    }
}
for (name in c("external_qc", "secondary_checks")) {
    path <- paste0(name, ".tsv")
    keys <- c(if (name == "external_qc") "ive_day" else "gsm", "chrom", "start")
    checks[[name]] <- check_columns(fread(file.path(out, path)), fread(file.path(ref, path)),
        name, keys, tolerance = 1e-11, relative = 1e-12)
}
secondary <- fread(file.path(out, "secondary_inputs.tsv"))
external <- fread(file.path(out, "external_sources.tsv"))
source_record <- fread(file.path(ref, "sources_external.tsv"))[root == "work"]
source_record[, file := basename(file)]
checks$external_hash <- check_columns(external, source_record, "Zhao hashes", "file", c("bytes", "sha256"))
historical <- fread("../investigations/progression/results/independent_qc.tsv")
sizes <- fread(file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mm10.chrom.sizes"),
               header = FALSE, col.names = c("chrom", "genomic_coverage"))
for (id in secondary$series) {
    relevant <- historical[mark == id]
    expected <- copy(sizes[chrom %in% autosomes])
    expected[, input_sha := secondary[series == id, sha256]]
    checks[[id]] <- check_columns(expected, relevant, paste(id, "hashes and lengths"), "chrom",
        c("genomic_coverage", "input_sha"))
}
write_comparisons(checks, "38df_scale_inputs.tsv")
