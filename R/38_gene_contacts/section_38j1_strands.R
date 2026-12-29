# 38_gene_contacts/section_38j1_strands.R
# Which pools and CpGs can be compared across evoC and deep EM?
# Unit  one measured strand of one mm10 CpG per pool in the frozen EM panel
# Inputs  the two targeted archives, panel list and metadata, 01 donor links
# Outputs  tables/strand_counts.rds, strand_coverage.tsv, strand_sources.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38j1_strands.R
# This starts at the returned strand counts. Neither extraction from the
# remote Zarr files nor the original molecule-level calling is repeated.

source("38_gene_contacts/strand_counts.R")
out <- gene_table_dir
panel_path <- Sys.getenv("EM_PANEL", "../investigations/direction/results/em_panel.parquet")
keys_path <- "../investigations/evoc_strands/extract/sites.tsv.gz"
evoc_path <- "../investigations/evoc_strands/input/evoc_strands.zip"
em_path <- "../investigations/em_strands/input/cg_strands.zip"
pilots <- c("ctrl_3139", "ctrl_3200", "mut_3391", "mut_3201")

# 38j.1  Align the two strand records by one-based forward-C position --------
# Open the decoder for field order, strand order and the EM conversion
# from reported percentages back to unique integer modified counts.
archives <- read_strand_archives(panel_path = panel_path, keys_path = keys_path,
                                evoc_path = evoc_path, em_path = em_path)
bridge <- archives$bridge
panel <- archives$panel
print(bridge[!is.na(pilot), .(pilot, sample, em_sample)])
stopifnot(identical(bridge[match(pilots, pilot), em_sample], c("ctrl_M1", "ctrl_M2", "mut_M1", "mut_M2")),
          all(is.na(bridge[sex == "F", pilot])), all(panel$background | panel$tail))
print(panel[, .N, by = .(background, tail)])

# 38j.2  Inspect one positive-depth observation in both chemistries ----------
# A pilot animal supplies just part of one adult pool. Deep EM and evoC
# share pools as well, so these are assay checks with overlapping donors.
sample <- bridge[pilot == pilots[1]]
ev <- archives$evoc[, , , sample$sample]
em <- archives$em[, , , sample$em_sample]
observed <- which(panel$background & rowSums(em[, , "n"] > 0) == 2L &
                  rowSums(ev[, , "T"] + ev[, , "C"] > 0) == 2L)[1]
print(panel[observed, .(chrom, pos0, start, background, tail)])
print(ev[observed, , ])
print(em[observed, , ])
coverage <- list()
for (id in dimnames(archives$em)[[4]]) {
    n <- archives$em[, , "n", id]
    coverage[[id]] <- data.table(sample = id, panel = nrow(n), plus = sum(n[, 1] > 0),
        minus = sum(n[, 2] > 0), both = sum(rowSums(n > 0) == 2L), both3 = sum(rowSums(n >= 3L) == 2L),
        reads = sum(n), modified = sum(archives$em[, , "mod", id]), max_depth = max(n))
}
print(rbindlist(coverage))
fwrite(rbindlist(coverage), file.path(out, "strand_coverage.tsv"), sep = "\t")
fwrite(archives$sources, file.path(out, "strand_sources.tsv"), sep = "\t")
saveRDS(archives, file.path(out, "strand_counts.rds"))
cat("Saved all 16 evoC and 8 EM count arrays in", out, "\n")
