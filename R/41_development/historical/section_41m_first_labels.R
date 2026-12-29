# 41_development/historical/section_41m_first_labels.R
# What does a missing overlap inside a list mean for a normal Zic site?
# Unit: one autosomal Zic peak with a published stage, per overlap assay.
# Inputs: 41e anchors and 41d reciprocal mapping table.
# Outputs: historical/rejected_labels.tsv and the mapping stage counts.
# Working directory: research/R
# Rscript 41_development/historical/section_41m_first_labels.R

suppressPackageStartupMessages(library(dplyr))
folder <- "41_development/tables"
out <- "41_development/historical"
zic <- readRDS(file.path(folder, "zic/anchors.rds"))
mapped <- readRDS(file.path(folder, "mm10_frank.rds"))
allowed <- c("Early", "Late", "Static")

# 1. The first parser accepted a missing cell but rejected a missing call
# next to a stage. Inspect the first rejected observation in workbook order.
first_accepts <- function(cells) {
    possible <- unique(cells)
    ok <- vapply(strsplit(possible, ",", fixed = TRUE), function(calls) {
        all(is.na(calls)) || all(trimws(calls) %in% allowed)
    }, logical(1))
    ok[match(cells, possible)]
}
accessibility <- zic %>%
    transmute(zic_key, zic_class, assay = "DNase", label = dhs_labels,
              accepted = first_accepts(dhs_labels), later_class = dhs_class)
first_row <- which(!accessibility$accepted)[1]
print(accessibility[first_row, ])

# 2. Count all losses that would follow from excluding these overlaps.
# The failed run made no exclusions. The later parser retained a mixed
# class, so these peaks never by themselves establish a unique stage.
acetylation <- zic %>%
    transmute(zic_key, zic_class, assay = "H3K27ac", label = ac_labels,
              accepted = first_accepts(ac_labels), later_class = ac_class)
rejected <- bind_rows(accessibility, acetylation) %>% filter(!accepted)
print(rejected %>% count(assay, later_class, zic_class))
stopifnot(all(rejected$later_class == "mixed"))
cat(n_distinct(rejected$zic_key), "unique Zic sites have at least one rejected list\n")
data.table::fwrite(rejected, file.path(out, "rejected_labels.tsv"), sep = "\t")

# 3. The Frank control set has an independent failure mode. Map back to
# the source base before imposing two distances on each mapped strand.
# In 41d, missing positions record failed round trips. Count these apart
# from the reciprocal positions whose flanking spacing changed.
retained <- data.frame(
    stage = c("Consensus", "Round trip", "Both 200 bp flanks", "Also both 1000 bp flanks"),
    kept = c(nrow(mapped), sum(!is.na(mapped$center)), sum(mapped$ok401, na.rm = TRUE),
             sum(mapped$ok2k, na.rm = TRUE))) %>%
    mutate(lost_this_step = lag(kept, default = kept[1]) - kept)
print(retained)
data.table::fwrite(retained, file.path(out, "mapped_sites.tsv"), sep = "\t")
cat("Saved historical label and mapping diagnostics in", out, "\n")
