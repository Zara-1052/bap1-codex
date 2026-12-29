# Rscript verification/contacts/check_37ab.R
# Verify complete public source, panel and overlap identities.
source("verification/contacts/compare.R")
reference <- "../investigations/nuclear/results"
current <- "37_nuclear/tables"
checks <- list()
read_table <- function(root, file) fread(file.path(root, file), sep = "\t", na.strings = c("", "NA"), integer64 = "double")
for (file in c("series_sources.tsv", "public_samples.tsv.gz", "external_runs.tsv.gz", "external_marks.tsv",
               "external_dip.tsv", "panel_overlap.tsv", "panel_inputs.tsv")) {
    r <- read_table(reference, file)
    a <- read_table(current, file)
    if (file == "panel_inputs.tsv") {
        # The known directory move did not alter the BED name or digest.
        r[, path := sub("/cool/megaenhancer_report/", "/cool/exploratory/megaenhancer_report/", path, fixed = TRUE)]
    }
    checks[[file]] <- check_columns(a, r, file, tolerance = 0, exact = names(r))
}
# Tolerances cover decimal conversion and the two alternative reductions
# of triplet averages. Keep all reported discrete decisions exact.
for (panel in c("enh", "gene", "ac", "etv_ac", "hgd", "lab")) {
    file <- paste0(panel, "_loci.tsv.gz")
    r <- read_table(reference, file)
    a <- read_table(current, file)
    checks[[file]] <- check_columns(a, r, file, tolerance = 5e-14, relative = 5e-15,
           exact = c("width", "center", "source_row", "row5j", "start", "end"))
    file <- paste0(panel, "_merged.tsv")
    r <- read_table(reference, file)
    a <- read_table(current, file)
    checks[[file]] <- check_columns(a, r, file, keys = c("chrom", "start", "end"))
}
for (file in c("perturbed_transcripts.tsv.gz", "long_transcripts.tsv.gz")) {
    r <- read_table(reference, file)
    a <- read_table("14_perturbations/tables", file)
    checks[[file]] <- check_columns(a, r, file, tolerance = 5e-14, relative = 5e-15,
           exact = c("width", "center", "source_row", "start", "end"))
}
write_comparisons(checks, "37ab.tsv")
