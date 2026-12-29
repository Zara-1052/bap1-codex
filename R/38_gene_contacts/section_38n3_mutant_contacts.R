# 38_gene_contacts/section_38n3_mutant_contacts.R
# Can we ask about the same partner choice in all four age by genotype groups?
# Unit  a 5 kb triplet with complete neighborhoods in all twelve libraries
# Inputs  32a/b maps, 38b support, 38n2 control choices
# Outputs  tables/shared_grid.rds, control_restriction.tsv, direct_mutant.tsv,
#          direct_mutant_pixels.tsv.gz, shared_reference.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38n3_mutant_contacts.R
#
# This later sensitivity follows the control analysis. The common mask
# includes mutant data, so it cannot replace the primary control selection.

source("38_gene_contacts/map_scores.R")
out <- gene_table_dir
maps <- "32_promoters/tables"
files <- fread(file.path(maps, "cooler_sources.tsv"))
files[, id := paste(age, sample, sep = "_")]
support <- readRDS(file.path(out, "map_support.rds"))
grid <- readRDS(file.path(out, "triples.rds"))
grid[, id := .I - 1L]
seed <- 450121L
rng <- reticulate::import("numpy", convert = FALSE)$random$default_rng(seed)

# 38n.5  Reconsider eligibility before comparing the measured contacts -------
# Recover the zero-based index of the original triplet even when its row
# number changes after requiring complete support in the six extra maps.
grids <- direct <- pixels <- compare <- curves <- list()
for (ch in autosomes) {
    b <- support[chrom == ch]
    prior <- grid[chrom == ch]
    valid <- b$safe3_all
    keep <- valid[prior$center + 1L] & valid[prior$same + 1L] & valid[prior$other + 1L]
    selected <- prior[keep]
    d <- selected[, .(center, same, other, chrom, focal, partner)]
    # Recompute the entire expected curve on the new common mask, even
    # for controls. Reusing the original ratios would miss that change.
    for (sample_name in c(controls, mutants)) {
        raw <- readRDS(file.path(maps, "maps", paste0(sample_name, "_", ch, ".rds")))
        weight <- b[[sample_name]]
        expected <- distance_curve(raw, weight, b$valid_all)
        result <- contact_scores(raw, weight, b$valid_all, d, expected, sample_name)
        key <- paste(ch, sample_name)
        curves[[key]] <- cbind(chrom = ch, sample = sample_name, expected)
        if (sample_name %in% mutants) {
            picked <- array_from_file(rng$choice(as.integer(nrow(d)), size = 2L, replace = FALSE)) + 1L
            checked <- check_raw_patch(files[id == sample_name, path], ch, sample_name, picked, d, raw,
                                       weight, expected, result)
            direct[[key]] <- checked$summary
            pixels[[key]] <- checked$pixels
        }
        for (side in c("same", "other")) {
            field <- paste(sample_name, "ice_area", side, sep = "_")
            set(d, j = field, value = float32(result[[field]]))
            if (sample_name %in% controls) {
                r <- cor(d[[field]], selected[[field]])
                if (!is.finite(r) || r <= .99) stop("Changed contact scale in ", key)
                compare[[paste(key, side)]] <- data.table(chrom = ch, sample = sample_name, arm = side,
                                                          n = nrow(d), r = r)
            }
        }
    }
    d[, id := selected$id]
    grids[[ch]] <- d
    cat(ch, nrow(d), "of", nrow(prior), "triplets retained\n")
}
shared <- rbindlist(grids)[order(id)]
stopifnot(!anyDuplicated(shared$id))
saveRDS(shared, file.path(out, "shared_grid.rds"))
write_precise(rbindlist(curves), file.path(out, "shared_reference.tsv.gz"))
write_precise(rbindlist(compare), file.path(out, "control_restriction.tsv"))
write_precise(rbindlist(direct), file.path(out, "direct_mutant.tsv"))
write_precise(rbindlist(pixels), file.path(out, "direct_mutant_pixels.tsv.gz"))
cat("Saved", nrow(shared), "common triplets representing", uniqueN(shared$focal), "focal genes in", out, "\n")
