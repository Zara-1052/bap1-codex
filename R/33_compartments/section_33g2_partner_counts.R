# 33_compartments/section_33g2_partner_counts.R
# How much trans-contact signal reaches the specified partner sets?
# Unit  one 100 kb source bin in one map under one target definition
# Inputs  33g1 reference bins and the original 100 kb upper triangles
# Outputs  33_compartments/tables/trans/{panel}_{map}.rds
# Working directory  research/R. Rscript 33_compartments/section_33g2_partner_counts.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/trans_partners.R")
setDTthreads(1L)
out <- "33_compartments/tables"
dir.create(file.path(out, "trans"), showWarnings = FALSE)
references <- readRDS(file.path(out, "trans_panels.rds"))
sources <- fread(file.path(out, "trans_sources.tsv"))
# Optional comma-separated IDs allow a single map to be inspected. With
# these unset, run both historical maps and both panels for all 12 libraries.
requested <- strsplit(Sys.getenv("HIC_TRANS_MAPS", ""), ",", fixed = TRUE)[[1]]
panels <- strsplit(Sys.getenv("HIC_TRANS_PANELS", "original,stable,early"), ",", fixed = TRUE)[[1]]
if (length(requested)) {
    stopifnot(all(requested %in% sources$id))
    sources <- sources[id %in% requested]
}

# 33g2.1  Historical Figure 4I used only adult merged maps ---------------
# In score_library(), inspect the good endpoint mask, the count by
# partner chromosome, then each observed/expected ratio over 18 partners.
# Dividing by all eligible target bins includes the zero observations.
for (panel in panels) {
    original <- panel == "original"
    selected <- sources[(id %in% c("ctrl", "mut")) == original]
    ref <- references[[panel]]
    stopifnot(!is.null(ref))
    for (j in seq_len(nrow(selected))) {
        row <- selected[j]
        cat("Counting", panel, row$id, "in", row$file, "\n")
        result <- score_library(row$file, references$sizes, ref, original)
        result$summary[, `:=`(id = row$id, sha256 = row$sha256, panel = panel)]
        print(result$summary[, .(id, total, included, valid)])
        if (original) {
            print(result$scores[1:3])
        } else {
            # 33g2.2  The later ratios compare A and B or active and
            # depleted at the same source bin in a single library.
            print(quantile(result$scores$balanced_AoverB, c(.01, .5, .99)))
            if (panel == "stable") stopifnot(nrow(result$scores) == nrow(ref))
        }
        file <- file.path(out, "trans", paste0(panel, "_", row$id, ".rds"))
        saveRDS(result, file)
        cat("Saved", file, "\n")
    }
}
