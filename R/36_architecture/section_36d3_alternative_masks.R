# 36_architecture/section_36d3_alternative_masks.R
# Does uneven assay coverage change which regions follow normal development?
# Unit  one megabase passing a stated mask, or one gene assigned to a window
# Inputs  36a2 raw maps, 36b2 published scores, 36c1 coverage and group labels,
#         03a genes and 33k switch atlas
# Outputs  36_architecture/tables/{masks.tsv,wide_profiles.tsv.gz,
#          wide_examples.tsv,wide_assignments.rds}
# Working directory  research/R. Rscript 36_architecture/section_36d3_alternative_masks.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/megabases.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/partner_density.R")
setDTthreads(1L)
out <- "36_architecture/tables"
reference <- readRDS(file.path(out, "reference.rds"))
colors <- readRDS(file.path(out, "published.rds"))
groups <- readRDS(file.path(out, "cell_groups.rds"))
libraries <- fread(file.path(out, "libraries.tsv"))$id
genes <- fread("03_regions/tables/genes.tsv.gz")
atlas <- fread("33_compartments/tables/switch_atlas.tsv",
               select = c("name","P13_change","adult_change","did","adult","control_age"))
labels <- c("B0","B14","B21","B56","F14","F56","old",paste0("S", 1:5))
examples <- c("Gabra6","Pmepa1","Bend7","Ntn1","Pkdcc","Clip4","Svil","Adgrl2","Pced1b","Auts2")

# 36d3.1  Recover windows lost to local lab coverage ----------------------
# Use the original strict >90% atlas threshold here. Compute PC1 and raw
# partner composition on their own finite supports within each mask.
wide <- reference$aut & is.finite(reference$cpg) & reference$support > .9
rows <- reference[wide, .(index = idx, chrom, center, start, end, n25, n100, valid)]
for (label in labels) {
    row <- groups[[label]]
    rows[, (label) := colMeans(colors[row, wide, drop = FALSE], na.rm = TRUE) * 1e6]
}
rows[, `:=`(mature = B56 - B14, h_age = F56 - F14)]
known <- is.finite(reference$cpg)
partner <- vapply(libraries, function(id) {
    raw <- readRDS(file.path(out, "maps", paste0(id, ".rds")))$raw
    contact <- unpack_map(raw, nrow(reference))
    diag(contact) <- 0
    partner_mean(contact[wide, known], reference$cpg[known] * 1e6)
}, numeric(nrow(rows)))
pc_fields <- paste0("pc_", libraries)
pc1 <- as.matrix(reference[wide, ..pc_fields])
measurements <- list(color = partner, pc = pc1)
masks <- list(full = rep(TRUE, nrow(rows)), half = rows$n25 >= 20, primary = rows$valid,
              complete = rows$n25 == 40 & rows$n100 == 10)
fits <- support <- list()
for (name in names(measurements)) {
    y <- measurements[[name]]
    delta <- hic_contrasts(y)
    for (contrast in colnames(delta)) rows[, (paste(name, contrast, sep = "_")) := delta[, contrast]]
    for (mask in names(masks)) {
        ok <- which(masks[[mask]] & rowSums(is.finite(y)) == ncol(y))
        support[[paste(name, mask)]] <- rows$index[ok]
        fit <- hic_projection(rows$mature[ok], y[ok, ], rows$chrom[ok], spatial = TRUE, subset_rows = TRUE)
        fits[[length(fits) + 1L]] <- cbind(fit$contrasts, mask = mask, score = name)
    }
}
effects <- rbindlist(fits)
print(effects[contrast == "interaction", .(score, mask, n, effect_per_sd, pearson)])

# 36d3.2  Revisit individual gene labels with the two assignment rules ----
# These loci were chosen after inspecting lab changes. Retain windows
# outside the primary mask and show the difference between a transcription
# start and a gene midpoint, particularly at Auts2.
chosen <- genes[name %in% examples & gene_type == "protein_coding"]
stopifnot(nrow(chosen) == length(examples), !anyDuplicated(chosen$name), !anyDuplicated(atlas$name))
locations <- chosen[, .(name, chrom, tss, gene_center = center)]
assignments <- list()
for (key in c("tss","center")) {
    idx <- megabase_index(chosen$chrom, chosen[[key]], reference)
    linked <- rows[match(idx, index), !c("index","chrom")]
    example <- cbind(locations, idx = idx, linked, assignment = key)
    assignments[[key]] <- atlas[example, on = "name"]
}
loci <- rbindlist(assignments)
print(loci[, .(name, assignment, idx, valid, mature, h_age, pc_controlAge, pc_adult)])
write_precise(effects, file.path(out, "masks.tsv"))
write_precise(rows, file.path(out, "wide_profiles.tsv.gz"))
write_precise(loci, file.path(out, "wide_examples.tsv"))
saveRDS(list(idx = rows$index, scores = measurements, included = support),
        file.path(out, "wide_assignments.rds"))
cat("Saved", nrow(rows), "wider windows and gene assignments in", out, "\n")
