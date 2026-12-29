# Rscript verification/contacts/check_33g2.R
# Direct comparison at unrounded 100 kb bins. Allow 1e-12 absolute
# for the order of weighted sums, ratios and log2. Counts are exact.
# Figure 4I reproduction also has an explicit original 1e-7 limit.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "33_compartments/tables"
cache <- "/data2/codex/work/retained/contacts/trans"
original <- "../investigations/contacts"
panel_i <- as.data.table(reticulate::py_to_r(reticulate::import("pandas", convert = FALSE)$read_csv(
    file.path(original, "source/panel_I_original.csv"))))
sources <- fread(file.path(out, "trans_sources.tsv"))
requested <- strsplit(Sys.getenv("HIC_TRANS_MAPS", ""), ",", fixed = TRUE)[[1]]
panels <- strsplit(Sys.getenv("HIC_TRANS_PANELS", "original,stable,early"), ",", fixed = TRUE)[[1]]
if (length(requested)) sources <- sources[id %in% requested]
checks <- list()
for (panel in panels) {
    selected <- sources[(id %in% c("ctrl", "mut")) == (panel == "original")]
    for (j in seq_len(nrow(selected))) {
        id <- selected$id[j]
        label <- paste0(panel, "_", id)
        z <- readRDS(file.path(out, "trans", paste0(label, ".rds")))
        stopifnot(z$summary$id == id, z$summary$sha256 == selected$sha256[j])
        values <- z$scores
        if (panel == "original") {
            v <- values[panel_i, on = .(chrom, b100)]
            source <- if (id == "ctrl") v$transA_WT else v$transA_KO
            errors <- abs(v$balanced_A - source)
            print(data.table(id, n = length(errors), matched = sum(is.finite(errors)), max = max(errors),
                             mean = mean(errors), r = cor(v$balanced_A, source)))
            stopifnot(all(errors < 1e-7))
            ref <- panel_i[, .(chrom, b100, balanced_A = source)]
            values <- v[, .(chrom, b100, balanced_A)]
        } else {
            if (panel == "early") {
                setnames(values, sub("_activeoverdepleted$", "_coding_tss", sub("_AoverB$", "_early_ac", names(values))))
                file <- paste0("early_", id, ".parquet")
            } else file <- paste0(id, ".parquet")
            ref <- read_parquet(file.path(cache, file))
        }
        checks[[label]] <- check_columns(values, ref, label, c("chrom", "b100"), tolerance = 1e-12)
    }
}
tag <- if (length(requested)) paste0("_", panels[1], "_", requested[1]) else ""
write_comparisons(checks, paste0("33g2", tag, ".tsv"))
