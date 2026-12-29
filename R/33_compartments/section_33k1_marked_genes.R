# 33_compartments/section_33k1_marked_genes.R
# At a marked transition, do the RNA and Hi-C libraries agree for one gene?
# Unit  an eligible gene with its TSS inside a marked control A-to-B bin
# Inputs  33j2 genes, 10b TEtranscripts comparison, 11a/e recovered RNA,
#         33g3 contact profiles, 34d/e DNA and chromatin columns
# Outputs  33_compartments/tables/{switch_atlas*,switch_reversal.tsv,
#          switch_RNA_sample_log2.tsv,switch_stability.tsv}
# Working directory  research/R. Rscript 33_compartments/section_33k1_marked_genes.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/switch_rna.R")
source("33_compartments/trajectory_measures.R")
setDTthreads(1L)
out <- "33_compartments/tables"
books <- "11_workbooks/tables"
regional <- "34_regional/tables"
trans <- readRDS(file.path(out, "trans/replicates.rds"))
assignment <- readRDS(file.path(out, "switch_tss_assignments.rds"))
# The original assembly read a ten-digit gene table. Save full precision
# for all newly linked measurements until the next explicit TSV handoff.
genes <- release_precision(assignment$genes[marked_AB == TRUE])
sample_inputs <- c(early = "p12_tads_inferred_integer_counts", adult = "adult_inferred_integer_counts")
contrasts <- c(age = "p12_tads_recovered_joint_ctrl_adult_vs_early",
               adj = "p12_tads_sex_adjusted_released_subset_genes",
               joint_mut = "p12_tads_recovered_joint_adult_mut_vs_ctrl")
workbook <- function(name) read_rna_table(file.path(books, paste0(name, ".tsv")))

# 33k1.1  Put the two adult groups on the same scale as the early controls
# The shared release includes only genes with integer counts at both ages.
# A missing row remains unmeasured. Each group averages individual logs.
young <- workbook(sample_inputs["early"])
mature <- workbook(sample_inputs["adult"])
adult_names <- setdiff(names(mature), "gene_symbol")
setnames(mature, adult_names, paste0("adult_", adult_names))
counts <- merge(young, mature, by = "gene_symbol", sort = FALSE)
factors <- fread(file.path(books, "p12_tads_recovered_joint_library_factors.tsv"))
stopifnot(identical(names(counts)[-1], factors$sample), !anyDuplicated(factors$sample))
index <- match(genes$gene, counts$gene_symbol)
values <- as.matrix(counts[index, -1, with = FALSE])
expression <- log2(sweep(values, 2L, factors$normalized_size_factor, "/") + 1)
libraries <- cbind(genes[, .(gene)], as.data.table(expression))
print(libraries[gene == "Pmepa1"])
write_precise(libraries, file.path(out, "switch_RNA_sample_log2.tsv"))
for (group in c("early","adult")) for (genotype in c("ctrl","mut")) {
    keep <- factors$stage == group & factors$condition == genotype
    stopifnot(sum(keep) == if (group == "adult") 7L else 5L)
    genes[, (paste0(group, "_", genotype, "_log_RNA")) := rowMeans(expression[, keep, drop = FALSE])]
}
genes[, RNA_mut_vs_early_ctrl := adult_mut_log_RNA - early_ctrl_log_RNA]
cat(sum(is.na(index)), "TSS labels absent from the common release\n")

# 33k1.2  Recovered estimates use symbols. The independent adult fit has
# a stable gene ID, so join it on the unversioned GENCODE identifier.
additional <- lapply(contrasts, workbook)
additional$te <- read_rna_table("10_rna/tables/adult_te_age_sex_adjusted_genes.tsv", "gene_id_unversioned")
for (name in names(additional)) {
    d <- additional[[name]]
    j <- if (name == "te") match(genes$ensembl, d$gene_id_unversioned) else match(genes$gene, d$gene_symbol)
    columns <- paste0(name, c("_lfc", "_q"))
    genes[, (columns) := .(d$log2FoldChange[j], d$padj[j])]
    cat(name, sum(is.na(j)), "missing labels\n")
}

# 33k1.3  Check all three controls at each age and every adult mutant ------
# The first transcribed base assigns the gene to its local 25 kb interval
# and to the larger 100 kb parent used to measure trans contacts.
multi <- readRDS(file.path(regional, "multi25.rds"))[clean == TRUE]
switches <- multi[flip & both]
i <- switches[genes, on = .(chrom, start = tss_bin), which = TRUE]
stopifnot(!anyNA(i))
fields <- c("P13_me3_bp","adult_me3_bp","me3_shared_bp",pc_fields)
genes <- cbind(genes, switches[i, ..fields])
pc <- as.matrix(genes[, ..pc_fields])
genes[, every_rep_flip := apply(pc[, 1:3], 1, min) > 0 & apply(pc[, 7:9], 1, max) < 0]
genes[, every_rep_A := apply(pc[, 10:12], 1, min) > 0]
genes[, every_pair_delta := apply(pc[, 10:12], 1, min) - apply(pc[, 7:9], 1, max)]
genes[, b100 := tss %/% 100000L]
parent <- trans[genes, on = .(chrom, b100), which = TRUE]
for (stage in c("P13","adult")) for (metric in c("balanced_AoverB","balanced_activeoverdepleted")) {
    columns <- paste(stage, pc_samples, metric, sep = "_")
    v <- as.matrix(trans[parent, ..columns])
    genes[, (paste(stage, metric, sep = "_")) := (v[, 4] + v[, 5] + v[, 6]) / 3 -
                                                 (v[, 1] + v[, 2] + v[, 3]) / 3]
}
effects <- readRDS(file.path(regional, "multi25_effects.rds"))
fields <- grep("_(baseline|response)$", names(effects), value = TRUE)
linked <- effects[genes, on = .(chrom, start = tss_bin), which = TRUE]
genes <- cbind(genes, effects[linked, ..fields])
stopifnot(!anyDuplicated(genes$gene))
print(genes[gene %in% c("Pmepa1","Ntn1","Bend7"), .(gene, tss, adult_ctrl, adult_mut, control_age, adult,
                   interaction, te_q, RNA_mut_vs_early_ctrl, adult_balanced_AoverB, adult_hmc_response)])

# 33k1.4  A measured reversal and a positive compartment are separate calls
# Repeat each support and direction test using the same gene subset.
calls <- rna_groups(genes)
genes[, `:=`(RNA_reversal = calls$reversal, RNA_reversal_interaction = calls$reversal_interaction)]
groups <- list(all = genes$marked_AB, higher = genes$held, still_A = genes$in_A,
              reversal = calls$reversal, A_reversal = genes$in_A & calls$reversal,
              A_interaction_reversal = genes$in_A & calls$reversal_interaction)
summarize <- function(take) {
    genes[take, .(n = .N, all_ctrl_flip = sum(every_rep_flip), all_mut_A = sum(every_rep_A),
            all_ctrl_flip_all_mut_A = sum(every_rep_flip & every_rep_A),
            all_delta_over_0.2 = sum(every_pair_delta > .2), positive_PC1_interaction = sum(did > 0),
            n_trans = sum(is.finite(adult_balanced_AoverB)),
            positive_trans_AoverB = sum(adult_balanced_AoverB > 0, na.rm = TRUE),
            n_TE = sum(is.finite(te_lfc)), significant_up_TE = sum(is_called(te_lfc, te_q)),
            joint_measurable = sum(is.finite(RNA_mut_vs_early_ctrl)),
            adult_mut_higher_than_early_ctrl = sum(RNA_mut_vs_early_ctrl > 0, na.rm = TRUE))]
}
summary <- rbindlist(lapply(groups, summarize), idcol = "subset")
print(summary)
selected <- c("gene","P13_ctrl","P13_change","adult_ctrl","adult_mut","adult_change","did",
   "every_rep_flip","every_rep_A","adult_balanced_AoverB","control_age","adult","interaction","alternate",
   "RNA_mut_vs_early_ctrl","te_lfc","te_q","P12_me3_response","adult_me3_response","adult_total_response","adult_hmc_response")
write_precise(genes, file.path(out, "switch_atlas.tsv"))
write_precise(genes[RNA_reversal == TRUE, ..selected], file.path(out, "switch_reversal.tsv"))
write_precise(summary, file.path(out, "switch_atlas_summary.tsv"))

# 33k1.5  Peak length can change while relative control signal stays similar
# Rank each library across every clean bin before selecting transitions.
metadata <- fread(file.path(regional, "multi25_metadata.tsv"))
mean_rank <- function(age) {
    tracks <- metadata[stage == age & mark == "me3" & condition == "ctrl", track]
    values <- as.matrix(multi[, ..tracks])
    rowMeans(apply(values, 2, rank, ties.method = "average") / nrow(multi) * 100)
}
rank_delta <- (mean_rank("adult") - mean_rank("P12"))[multi$flip & multi$both]
ratio <- switches$adult_me3_bp / switches$P13_me3_bp
stability <- data.table(total = nrow(switches), changed_twofold_coverage = sum(ratio >= 2 | ratio <= .5),
            no_overlap = sum(switches$me3_shared_bp == 0), median_relative_rank_shift = median(rank_delta),
            up_10_rank_points = sum(rank_delta >= 10), down_10_rank_points = sum(rank_delta <= -10),
            median_abs_rank_change = median(abs(rank_delta)))
print(stability)
write_precise(stability, file.path(out, "switch_stability.tsv"))
write_precise(cbind(switches[, .(chrom,start,end,me3_shared_bp)], rank_delta, ratio),
              file.path(out, "switch_stability_bins.tsv.gz"))
cat("Saved every gene and individual RNA value in", out, "\n")
