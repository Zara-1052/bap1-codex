# 36_architecture/section_36e2_regional_rna.R
# Do RNA fragments and expressed coding genes give the same regional signal?
# Unit  one adult RNA interval or a coding gene start, then a 1 Mb mean
# Inputs  36e1 bins, 34a–b counts and TMM, 03a genes, 11 workbooks, 33 switch RNA
# Outputs  36_architecture/tables/{genes.tsv.gz,gene_support.tsv.gz,
#          switches_remeasured.tsv,omics_tracks.tsv,omics_values.tsv.gz,omics.rds}
# Working directory  research/R. Rscript 36_architecture/section_36e2_regional_rna.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/region_marks.R")
source("36_architecture/megabases.R")
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
data <- readRDS(file.path(out, "dna_histones.rds"))
genes <- fread("03_regions/tables/genes.tsv.gz")
adult_counts <- fread("34_regional/tables/rna_bin_counts.tsv.gz")
rna <- as.data.table(tsv_decimal("34_regional/tables/rna_bin_libraries.tsv"))
switches <- after_export(fread("33_compartments/tables/switch_RNA_sample_log2.tsv"), 10L)
directory <- "11_workbooks/tables"
young <- fread(file.path(directory, "p12_tads_inferred_integer_counts.tsv"))
adult <- fread(file.path(directory, "adult_inferred_integer_counts.tsv"))
factors <- as.data.table(tsv_decimal(file.path(directory, "p12_tads_recovered_joint_library_factors.tsv")))
minimum <- 50

# 36e2.1  Compare summing adult CPM with averaging sub-bin logs ------------
# TMM offsets come from the full eligible 25 kb set. Do not recalculate
# them after restricting to regions with adequate atlas support.
ids <- rna$sample
stopifnot(identical(ids, paste0("RNAseqLate", rep(c("Ctrl","Mut"), each = 7), 1:7)),
          all(colSums(adult_counts[, ..ids]) >= rna$assigned_in_analysis),
          !anyDuplicated(adult_counts, by = bed_keys), !anyDuplicated(data$bins, by = bed_keys))
matched <- adult_counts[data$bins, on = bed_keys]
unmatched <- matched[is.na(RNAseqLateCtrl1)]
if (nrow(unmatched)) { print(unmatched[1]); stop("Missing adult RNA interval") }
regional_id <- match(matched$idx, data$coordinates$idx)
cpm <- sweep(as.matrix(matched[, ..ids]), 2L, rna$effective / 1e6, "/")
n <- nrow(data$coordinates)
summed <- log2(group_totals(regional_id, cpm, n) + .1)
average_log <- group_totals(regional_id, log2(cpm + .1), n) / data$coordinates$n25
colnames(summed) <- paste0(ids, "_RNA_sum")
colnames(average_log) <- paste0(ids, "_RNA_sub")
bulk <- rbindlist(lapply(c("RNA_sum","RNA_sub"), function(key) {
    copy(rna)[, `:=`(track = paste(sample, key, sep = "_"), condition = rep(c("ctrl","mut"), each = 7),
                    mark = key, unit = "log2 CPM + 0.1")]
}))

# 36e2.2  Require an unambiguous gene and evidence at both ages -----------
# Match the workbook release by symbol. Assign the transcription start,
# even if the coding interval spans another megabase. For each age use
# the pooled mean normalized count across both genotypes as the gate.
stopifnot(!anyDuplicated(young$gene_symbol), !anyDuplicated(adult$gene_symbol))
gene_columns <- setdiff(names(adult), "gene_symbol")
setnames(adult, gene_columns, paste0("adult_", gene_columns))
counts <- merge(young, adult, by = "gene_symbol", sort = FALSE)
stopifnot(identical(names(counts)[-1], factors$sample))
coding <- genes[clean & !ambiguous_symbol & gene_type == "protein_coding" & chrom %in% autosomes]
stopifnot(!anyDuplicated(coding$name))
coding[, idx := megabase_index(chrom, tss, grid)]
coding[, `:=`(in_early = name %in% young$gene_symbol, in_adult = name %in% adult$gene_symbol,
             in_region = idx %in% data$coordinates$idx)]
print(coding[, .N, by = .(in_early, in_adult, in_region)])
write_precise(coding[, .(name, gene_id, chrom, tss, idx, in_early, in_adult, in_region)],
              file.path(out, "gene_support.tsv.gz"))
eligible <- coding[in_early & in_adult & in_region]
libraries <- factors$sample
raw <- as.matrix(counts[match(eligible$name, gene_symbol), ..libraries])
normalized <- sweep(raw, 2L, factors$normalized_size_factor, "/")
eligible[, abundant := rowMeans(normalized[, 1:10]) >= minimum & rowMeans(normalized[, 11:24]) >= minimum]
expression <- log2(normalized + 1)
by_gene <- cbind(eligible[, .(name, chrom, tss, idx, abundant)], as.data.table(expression))
print(by_gene[name == "Gabra6", .(name, idx, abundant, young_ctrl_1, adult_ctrl10)])
cat(sum(eligible$abundant), "genes in", uniqueN(eligible[abundant == TRUE, idx]), "windows\n")

# 36e2.3  Inspect the overlap with the narrower switch-gene table ---------
# These measurements offer an independent sample-column and orientation
# check. Compare only complete, shared genes on the same log scale.
present <- switches[complete.cases(switches) & gene %in% eligible$name]
stopifnot(nrow(present) > 50L)
at_switch <- expression[match(present$gene, eligible$name), , drop = FALSE]
difference <- abs(at_switch - as.matrix(present[, ..libraries]))
check <- data.table(name = present$gene, max_abs_error = apply(difference, 1, max))
print(check[which.max(max_abs_error)])
stopifnot(max(difference) < 1e-6)

# 36e2.4  Give each eligible gene equal weight in its region --------------
# The gene-based mean stays missing if no expressed coding start is
# available. Keep every region in the lab table for all other assays.
included <- which(eligible$abundant)
group <- match(eligible$idx[included], data$coordinates$idx)
k <- order(group, method = "radix")
totals <- group_totals(group[k], expression[included[k], ], n)
per_region <- tabulate(group, n)
gene_signal <- totals / ifelse(per_region > 0, per_region, NA_real_)
factors[stage == "early", stage := "P12"]
factors[, `:=`(track = sample, mark = "RNA_gene", unit = "log2 normalized + 1")]
metadata <- rbindlist(list(data$metadata, bulk, factors), use.names = TRUE, fill = TRUE)
values <- cbind(data$values, as.data.table(summed), as.data.table(average_log), as.data.table(gene_signal))
stopifnot(!anyDuplicated(metadata$track), setequal(metadata$track, setdiff(names(values), "idx")))
write_precise(check, file.path(out, "switches_remeasured.tsv"))
write_precise(by_gene, file.path(out, "genes.tsv.gz"))
write_precise(metadata, file.path(out, "omics_tracks.tsv"))
write_precise(values, file.path(out, "omics_values.tsv.gz"))
saveRDS(list(values = values, metadata = metadata, n_genes = per_region, n_common = data$n_common),
        file.path(out, "omics.rds"))
cat("Saved", nrow(metadata), "molecular measurements per megabase in", out, "\n")
