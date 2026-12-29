# Rscript verification/contacts/check_34ab.R
# Same featureCounts and edgeR versions. Counts, ages, group labels and
# intervals are exact. Allow 1e-11 absolute and 1e-13 relative for reading
# 15-digit doubles. The effective library totals can exceed ten million.
source("verification/contacts/compare.R")
folder <- "34_regional/tables"
prior <- "../investigations/contacts/results"
libraries <- fread(file.path(folder, "rna_bin_library_map.tsv"))
keys <- c("chrom", "start", "end")
checks <- list()
for (name in c("counts.tsv.gz", "qc.tsv", "libraries.tsv", "logcpm.tsv.gz")) {
    f <- paste0("rna_bin_", name)
    out <- fread(file.path(folder, f))
    ref <- fread(file.path(prior, f))
    exact <- name %in% c("counts.tsv.gz", "qc.tsv")
    checks[[f]] <- check_columns(out, ref, paste("RNA", name),
        switch(name, qc.tsv = "Status", libraries.tsv = "sample", keys),
        exact = if (exact) names(ref) else c("n_empty", "median", "age_days", "assigned_in_analysis", "counts"),
        tolerance = 1e-11, relative = 1e-13)
}
raw_sources <- fread(file.path(prior, "rna_bin_sources.tsv"))
files <- libraries$path
known <- raw_sources[match(files, raw_sources$path)]
stopifnot(all(known$bytes == file.size(files)))
sha <- vapply(files, function(path) strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ")[[1L]][1], character(1))
manifest <- data.table(sample = libraries$te_sample, path = files, sha256 = sha, verified = sha == known$sha256)
fwrite(manifest, "verification/contacts/34a_sources.tsv", sep = "\t")
stopifnot(all(manifest$verified))
write_comparisons(checks, "34ab_counts_and_normalization.tsv")
