# 38_gene_contacts/section_38n2_control_contacts.R
# Which equidistant partner has a higher contact frequency in controls?
# Unit  one 5 kb triplet or a set of reflected pairs, in each Hi-C library
# Inputs  32b Cooler bands and original HDF5 files, 38b support, 38c and 38n1
# Outputs  tables/triples.rds, peak_contacts.rds, reference.tsv.gz, direct.tsv,
#          direct_pixels.tsv.gz and peak_pair_scores/
# Working directory  research/R. Rscript 38_gene_contacts/section_38n2_control_contacts.R

source("38_gene_contacts/map_scores.R")
out <- gene_table_dir
maps <- "32_promoters/tables"
files <- fread(file.path(maps, "cooler_sources.tsv"))
files[, id := paste(age, sample, sep = "_")]
folder <- file.path(out, "peak_pair_scores")
dir.create(folder, showWarnings = FALSE)
support <- readRDS(file.path(out, "map_support.rds"))
opportunities <- readRDS(file.path(out, "opportunities.rds"))
mirrors <- readRDS(file.path(out, "mirrors.rds"))
peaks <- readRDS(file.path(out, "peak_DNA.rds"))
seed <- 450121L
rng <- reticulate::import("numpy", convert = FALSE)$random$default_rng(seed)

# 38n.3  Inspect one triplet before extending to all maps --------------------
# A 3 by 3 patch supplies nine pixels, each with its own distance and
# hence its own expected count. Include observed zeros in the expectation.
example <- opportunities[1]
ch <- example$chrom
library_id <- controls[1]
base <- support[chrom == ch]
band <- readRDS(file.path(maps, "maps", paste0(library_id, "_", ch, ".rds")))
curve <- distance_curve(band, base[[library_id]], base$valid)
print(example)
print(curve[abs(lag5 - abs(example$center - example$same)) <= 2])
print(contact_scores(band, base[[library_id]], base$valid, example, curve, library_id))

# 38n.4  Use all six control maps on common support --------------------------
# At the peak comparison the same genomic contact can occur several times
# if different CpG pairs map to the same 5 kb bins. Preserve that weighting.
grids <- reduced <- curves <- direct <- pixels <- list()
for (ch in autosomes) {
    b <- support[chrom == ch]
    t <- opportunities[chrom == ch]
    p <- mirrors[chrom == ch]
    locations <- rbind(t[, ..arms], p[, ..arms])
    scores <- list()
    for (sample_name in controls) {
        raw <- readRDS(file.path(maps, "maps", paste0(sample_name, "_", ch, ".rds")))
        weight <- b[[sample_name]]
        expected <- distance_curve(raw, weight, b$valid)
        result <- contact_scores(raw, weight, b$valid, locations, expected, sample_name)
        scores[[sample_name]] <- result
        key <- paste(ch, sample_name)
        curves[[key]] <- cbind(chrom = ch, sample = sample_name, expected)
        picked <- array_from_file(rng$choice(as.integer(nrow(locations)), size = 2L, replace = FALSE)) + 1L
        path <- files[id == sample_name, path]
        checked <- check_raw_patch(path, ch, sample_name, picked, locations, raw, weight, expected, result)
        direct[[key]] <- checked$summary
        pixels[[key]] <- checked$pixels
    }
    observed <- do.call(cbind, unname(scores))
    stopifnot(!anyDuplicated(names(observed)), all(paste0(controls, "_ice_area_same") %in% names(observed)))
    # The historical grid stores float32. The individual peak pair values
    # are retained at full precision until they have been averaged per peak.
    grid <- observed[seq_len(nrow(t))]
    measurements <- as.data.table(float32(as.matrix(grid)))
    grids[[ch]] <- cbind(t[, !"chrom"], measurements, chrom = ch)
    pairs <- cbind(p[, .(peak)], observed[nrow(t) + seq_len(nrow(p))])
    saveRDS(pairs, file.path(folder, paste0(ch, ".rds")))
    reduced[[ch]] <- pairs[, lapply(.SD, mean), by = peak]
    cat(ch, nrow(t), "grid triplets,", nrow(p), "site pairs,", nrow(reduced[[ch]]), "peaks\n")
}
grid <- rbindlist(grids)
summary <- rbindlist(reduced)
stopifnot(!anyDuplicated(grid, by = c("chrom", arms)), !anyDuplicated(summary$peak),
          !anyDuplicated(peaks$peak), setequal(peaks$peak, summary$peak))
peak_contacts <- cbind(peaks, summary[match(peaks$peak, peak), !"peak"])
saveRDS(grid, file.path(out, "triples.rds"))
saveRDS(peak_contacts, file.path(out, "peak_contacts.rds"))
write_precise(rbindlist(curves), file.path(out, "reference.tsv.gz"))
write_precise(rbindlist(direct), file.path(out, "direct.tsv"))
write_precise(rbindlist(pixels), file.path(out, "direct_pixels.tsv.gz"))
cat("Saved", nrow(grid), "grid scores and", nrow(peak_contacts), "peak scores in", out, "\n")
