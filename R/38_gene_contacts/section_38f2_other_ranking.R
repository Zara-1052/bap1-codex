# 38_gene_contacts/section_38f2_other_ranking.R
# How would a second normal reference rank the same 5 kb intervals?
# Unit  H3K27ac IP and matching input at each 38f1 position at P7 and P21
# Inputs  38f1 scale_input, four Laas BigWigs and the archived file manifest
# Outputs  tables/secondary.rds, secondary_checks.tsv, secondary_inputs.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38f2_other_ranking.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/profile_tracks.R")
source("shared/precision.R")
out <- gene_table_dir
grid <- readRDS(file.path(out, "scale_input.rds"))[, .(chrom, start, gene)]
bigwig <- file.path(Sys.getenv("WORK", "/data2/codex/work"), "retained/polycomb/laas_bw")
metadata <- fread("../investigations/polycomb/results/laas_original_files.tsv")
sizes <- fread(file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mm10.chrom.sizes"),
               header = FALSE, col.names = c("chrom", "bp"))

# 38f.5  Verify the reference series and sample roles ------------------------
# These are independent measures of normal activity. The ranking in 38g
# uses their log ratio after adding .01 to each mean separately.
metadata[, series := paste(age, role, sep = "_")]
stopifnot(!anyDuplicated(metadata$series),
          setequal(metadata$series, c("P7_IP", "P7_input", "P21_IP", "P21_input")),
          !anyDuplicated(grid, by = c("chrom", "start")))
print(metadata[, .(gsm, cell, age, role, series)])
secondary <- copy(grid)
checks <- sources <- list()

# 38f.6  Average all bases and independently query nine bins per chromosome --
for (i in seq_len(nrow(metadata))) {
    id <- metadata$gsm[i]
    key <- metadata$series[i]
    path <- file.path(bigwig, paste0(id, ".bw"))
    hash <- source_hash(path)
    if (hash != metadata$sha256[i]) stop("File differs from the source record for ", id)
    sources[[key]] <- data.table(gsm = id, series = key, bytes = file.size(path), sha256 = hash)
    measured <- profile_bins(grid, path, sizes, per_chromosome = 9L, atol = 1e-8, rtol = 1e-6)
    checks[[key]] <- cbind(gsm = id, series = key, measured$checks)
    set(secondary, j = key, value = measured$signal)
    print(quantile(measured$signal))
}
check <- rbindlist(checks)
setnames(check, c("per_base", "source_stats"), c("mean", "direct"))
print(head(check))
write_precise(check, file.path(out, "secondary_checks.tsv"))
fwrite(rbindlist(sources), file.path(out, "secondary_inputs.tsv"), sep = "\t")
saveRDS(secondary, file.path(out, "secondary.rds"))
cat("Saved all four tracks at", nrow(secondary), "positions in", out, "\n")
