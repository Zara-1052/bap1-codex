# 38_gene_contacts/section_38d2_normal_activity.R
# Which sampled regions are normally active in an independent cerebellum?
# Unit  external expression per gene, H3K27ac per 5 kb grid position
# Inputs  38a/c genes and grid, 15 Sepp reference, three Zhao control BigWigs
# Outputs  tables/external.rds, external_qc.tsv, external_sources.tsv,
#          external_gene_eligibility.tsv.gz, zhao_by_day/
# Working directory  research/R. Rscript 38_gene_contacts/section_38d2_normal_activity.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/profile_tracks.R")
source("shared/precision.R")
out <- gene_table_dir
day_dir <- file.path(out, "zhao_by_day")
dir.create(day_dir, showWarnings = FALSE)
work <- Sys.getenv("WORK", "/data2/codex/work")
files <- file.path(work, "downloads/nuclear")
grid <- readRDS(file.path(out, "grid.rds"))
genes <- readRDS(file.path(out, "genes.rds"))
sepp <- fread("15_cell_identity/tables/sepp_gene_reference.tsv.gz")
sizes <- fread(file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mm10.chrom.sizes"),
               header = FALSE, col.names = c("chrom", "bp"))
days <- c(4L, 8L, 14L)
pseudocount <- .05
ages <- c("P7", "P14", "adult")

# 38d.6  Join normal RNA by stable gene ID -----------------------------------
# Retain a version change or a name difference, but require a protein-coding
# annotation in the external study. A missing reference prevents that gene
# from entering the scale comparison even if we have many CpGs for it.
assigned <- genes[match(grid$gene, row_id)]
stopifnot(all(assigned$keep), !anyDuplicated(sepp$gid))
stable <- sub("\\..*$", "", assigned$gene_id)
ref <- sepp[match(stable, gid)]
coding <- !is.na(ref$feature_type) & ref$feature_type == "protein_coding"
same_name <- coding & !is.na(ref$symbol) & ref$symbol == assigned$name
external <- cbind(grid[, .(chrom, start, gene)], gene_id = assigned$gene_id, symbol_match = same_name)
for (age in ages) {
    key <- paste0(age, "_GC_defined_")
    stopifnot(all(ref[[paste0(key, "n_donors")]][coding] == 2L))
    for (population in c("gc", "other")) {
        cpm <- ref[[paste0(key, "mean_", population, "_cpm")]]
        value <- ifelse(coding, log2(cpm + .5), NA_real_)
        set(external, j = paste0(age, "_", population), value = value)
    }
}
eligibility <- unique(data.table(gene = grid$gene, gene_id = assigned$gene_id, symbol = assigned$name,
    sepp_symbol = ref$symbol, identifier = !is.na(ref$gid), coding, same_name,
    adult_available = is.finite(external$adult_gc)))
stopifnot(!anyDuplicated(eligibility$gene))
print(eligibility[, .N, by = .(identifier, coding, same_name, adult_available)])
print(head(eligibility[adult_available == FALSE]))
fwrite(eligibility, file.path(out, "external_gene_eligibility.tsv.gz"), sep = "\t")

# 38d.7  Measure unzoomed H3K27ac over every complete interval ---------------
# Labeling was at P6. Days 4, 8 and 14 correspond to P10, P14 and P20.
# First average the per-base intensity, then take the offset logarithm.
# Save the raw averages too. These three scores come from single reference
# tracks and cannot supply replication for the mutant comparison.
sources <- checks <- list()
for (day in days) {
    track <- paste0("GSE339012_H3K27ac_IVEd", day, "_ctrl.bigwig")
    path <- file.path(files, track)
    label <- paste0("ac", day + 6L)
    sources[[label]] <- data.table(ive_day = day, activity_score = label, file = track,
        bytes = file.size(path), sha256 = source_hash(path))
    measured <- profile_bins(grid, path, sizes, per_chromosome = 5L, atol = 2e-7, rtol = 2e-6)
    print(quantile(measured$signal))
    saveRDS(measured, file.path(day_dir, paste0(label, ".rds")))
    checks[[label]] <- cbind(ive_day = day, measured$checks)
    external[, (label) := log2(measured$signal + pseudocount)]
}
print(head(external[gene %in% genes[name == "Kirrel3", row_id]]))
write_precise(rbindlist(checks), file.path(out, "external_qc.tsv"))
fwrite(rbindlist(sources), file.path(out, "external_sources.tsv"), sep = "\t")
saveRDS(external, file.path(out, "external.rds"))
cat("Saved", nrow(external), "external annotations in", out, "\n")
