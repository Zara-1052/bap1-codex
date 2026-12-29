# 38_gene_contacts/section_38f1_scale_population.R
# Which genes have enough positions to compare their own high and low bins?
# Unit  an observed 5 kb bin belonging to one eligible protein-coding gene
# Inputs  38c grid, 38d annotation and normal activity, 38e local RNA, 34b TMM
# Outputs  tables/rna_5kb.rds, scale_candidates.tsv.gz, scale_input.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38f1_scale_population.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/outcomes.R")
out <- gene_table_dir
grid <- readRDS(file.path(out, "grid.rds"))
states <- readRDS(file.path(out, "states.rds"))
normal <- readRDS(file.path(out, "external.rds"))
counts <- fread(file.path(out, "rna_5kb_counts.tsv.gz"))
rna <- fread("34_regional/tables/rna_bin_libraries.tsv")
minimum_positions <- 6L
example_gene <- "Kirrel3"
histones <- c("c_adult_ac", "c_adult_atac", "c_adult_ub")
shifts <- c("d_adult_ac", "d_adult_atac", "d_adult_ub")
external_scores <- c("ac10", "ac14", "ac20", "P7_gc", "P14_gc", "adult_gc", "P7_other", "P14_other", "adult_other")

# 38f.1  One row per occupied chromosome and start --------------------------
# Keep the original bin order because a later tie can depend on it.
keys <- c("chrom", "gene", "start")
for (table in list(states, normal)) {
    stopifnot(all(vapply(keys, function(k) all(grid[[k]] == table[[k]]), logical(1))))
}
stopifnot(all(states$gene_id == normal$gene_id), !anyDuplicated(counts, by = c("chrom", "start")))
location <- counts[grid, on = .(chrom, start), which = TRUE]
if (anyNA(location)) { print(grid[which(is.na(location))[1]]); stop("Missing 5 kb RNA interval.") }
samples <- rna$sample
stopifnot(identical(samples, names(counts)[-(1:3)]), all(grepl("Ctrl", samples[1:7])),
          all(grepl("Mut", samples[8:14])), !anyDuplicated(location))
local <- cbind(grid[, .(chrom, start, gene)], counts[location, ..samples])
saveRDS(local, file.path(out, "rna_5kb.rds"))

# 38f.2  Fix the effective library denominator from the 25 kb analysis -------
# A log difference of group means and the mean of paired log differences
# answer different questions. This section uses the former with an offset.
library_counts <- as.matrix(local[, ..samples])
local_cpm <- sweep(library_counts * 1e6, 2, rna$effective, "/")
control <- rowMeans(local_cpm[, 1:7])
mutant <- rowMeans(local_cpm[, 8:14])
x <- cbind(states[, c(keys, geometry, histones, shifts), with = FALSE],
           normal[, ..external_scores])
x[, RNA := log2(.1 + control)]
x[, RNA_diff := log2(.1 + mutant) - RNA]
x[, RNA_total := rowSums(library_counts)]
x[, RNA_c := rowSums(library_counts[, 1:7])]
x[, rna_exact := states$rna_exact]
x[, names_match := normal$symbol_match]
print(quantile(x$RNA_c, c(0, .1, .25, .5, .75, .9, 1)))
print(x[, .(no_RNA = sum(RNA_total == 0), no_control_RNA = sum(RNA_c == 0))])

# 38f.3  Keep P12 predictors separate from adult outcomes -------------------
# The first four offsets are P12 controls. Each adult suffix now means a
# batch-specific change in points averaged over female and male contrasts.
x <- cbind(x, dna_features(grid, "P", 0:3))
adult <- bin_chemistry(grid)
for (mark in c("T", "F", "H", "M")) {
    paired <- adult_batches(adult[[mark]])
    x[, (paste0(mark, 1:2)) := list(paired[, 1], paired[, 2])]
}

# 38f.4  Count distinct sampled positions and check external RNA -------------
# Retain every candidate in a separate table, including a gene that fails
# both rules. Genes with measured RNA equal to zero can still enter.
x[, bin_count := .N, by = gene]
candidates <- unique(data.table(gene = x$gene, gene_id = states$gene_id, name = states$name,
    chrom = x$chrom, bin_count = x$bin_count, enough = x$bin_count >= minimum_positions,
    reference = is.finite(x$adult_gc)))
stopifnot(!anyDuplicated(candidates$gene))
candidates[, selected := enough & reference]
print(candidates[, .(genes = .N, bins = sum(bin_count)), by = .(enough, reference, selected)])
print(candidates[name == example_gene])
unselected <- candidates[selected == FALSE]
print(head(unselected))
eligible <- x[gene %in% candidates[selected == TRUE, gene]]
eligible[, cc := as.integer(sub("chr", "", chrom))]
stopifnot(all(eligible$bin_count >= minimum_positions), !anyNA(eligible),
          !anyDuplicated(eligible, by = c("chrom", "start")))
print(head(eligible[gene %in% candidates[name == example_gene, gene], .(start, ac20, adult_gc, H1, H2, T1, T2)]))
fwrite(candidates, file.path(out, "scale_candidates.tsv.gz"), sep = "\t")
saveRDS(eligible, file.path(out, "scale_input.rds"))
cat("Saved", nrow(eligible), "bins in", uniqueN(eligible$gene), "eligible genes in", out, "\n")
