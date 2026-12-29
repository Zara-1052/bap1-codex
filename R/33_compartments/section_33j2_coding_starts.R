# 33_compartments/section_33j2_coding_starts.R
# If we assign each gene by its first transcribed base, how often does RNA reverse?
# Unit  one autosomal GENCODE vM25 coding gene with interpretable RNA and PC1
# Inputs  03b genes, 33a and 33j1, early and adult normalized workbook counts
# Outputs  33_compartments/tables/switch_genes_* and switch_tss_assignments.rds
# Working directory  research/R. Rscript 33_compartments/section_33j2_coding_starts.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/switch_rna.R")
setDTthreads(1L)
out <- "33_compartments/tables"
genes <- fread("03_regions/tables/genes.tsv.gz")
bins <- readRDS(file.path(out, "pc1_bins.rds"))
ticks <- fread(file.path(out, "exact_signs.tsv.gz"))
earlier <- readRDS(file.path(out, "age_rna_memberships.rds"))
rna <- earlier$inputs$values
stopifnot(all(genes$gene_type == "protein_coding"),
          all(genes$tss == ifelse(genes$strand == "+", genes$start, genes$end - 1L)))
stopifnot(identical(bins$chrom, ticks$chrom), all(bins$start == ticks$start))

# 33j2.1  Start with all genes. Do not select on the earlier linked labels.
# Reject both rows of a duplicated symbol and keep a first reason for
# every exclusion. Many genes can still share a single measured TSS bin.
genes[, tss_bin := tss %/% 25000L * 25000L]
unique_symbol <- !genes$ambiguous_symbol & !duplicated(genes$name) & !duplicated(genes$name, fromLast = TRUE)
bin_id <- bins[genes, on = .(chrom, start = tss_bin), which = TRUE]
rna_id <- match(genes$name, rna$gene)
complete_rna <- complete.cases(rna[rna_id, .(control_age, adult, control_age_padj, adult_padj)])
selection <- genes[, .(gene_id, name, chrom, strand, tss, tss_bin, clean)]
selection[, `:=`(unique_symbol = unique_symbol, pc1_row = bin_id, adult_row = rna_id,
                 bin_clean = bins$clean[bin_id], complete_rna = complete_rna)]
selection[, reason := fcase(!unique_symbol, "ambiguous symbol", is.na(pc1_row), "no PC1 bin",
              !clean, "masked gene", !bin_clean, "masked bin", is.na(adult_row), "no adult symbol",
              !complete_rna, "incomplete contrasts", default = "included")]
print(selection[, .N, by = reason])
write_precise(selection, file.path(out, "switch_genes_selection.tsv.gz"))
take <- which(selection$reason == "included")
eligible <- cbind(genes[take], bins[bin_id[take], .(bin_clean = clean, flip, both, never, held, in_A,
         P13_ctrl, adult_ctrl, P13_change, adult_change, adult_mut, did)], rna[rna_id[take]])
stopifnot(!anyDuplicated(eligible$gene), identical(eligible$name, eligible$gene))
eligible[, marked_AB := both & flip]
print(eligible[gene == "Pmepa1", .(chrom, tss, tss_bin, P13_ctrl, adult_ctrl, adult_mut, control_age, adult)])

# 33j2.2  How often does the earlier nearest label have its TSS inside?
# Check the same chromosome and half-open 100 kb span. A zero distance
# means the TSS base lies in the interval. Keep unassigned rows missing.
linked <- merge(earlier$recorded, eligible[, .(chrom, gene, tss, tss_bin, marked_AB)],
                by = c("chrom", "gene"), all.x = TRUE, sort = FALSE)
stopifnot(nrow(linked) == nrow(earlier$recorded))
linked[, inside_100 := !is.na(tss) & tss >= b100 * 100000 & tss < (b100 + 1) * 100000]
linked[, within_flip := inside_100 & !is.na(marked_AB) & marked_AB]
linked[, distance := pmax(0, b100 * 100000 - tss, tss - (b100 + 1) * 100000 + 1)]
print(linked[, .(rows = .N, genes = uniqueN(gene), mapped = uniqueN(gene[!is.na(tss)]),
                 inside = uniqueN(gene[inside_100]), in_switch = uniqueN(gene[within_flip]))])
write_precise(linked, file.path(out, "switch_genes_annotation.tsv"))

# 33j2.3  Distinguish an observed decline, a large decline and a reversal
# A reversal requires both significant contrasts in the specified directions.
# The significance of the genotype-by-age coefficient is a separate test.
cases <- rna_groups(eligible)
populations <- function(x) {
    list(all = rep(TRUE, nrow(x)), young_A = x$P13_ctrl > 0, AB = x$flip,
       AB_unmarked = x$never & x$flip, AB_marked = x$marked_AB,
       AB_marked_higher = x$marked_AB & x$held, AB_marked_still_A = x$marked_AB & x$in_A,
       AB_marked_rest = x$marked_AB & !x$held)
}
summarize_starts <- function(x) {
    groups <- populations(x)
    histories <- list(any = rep(TRUE, nrow(x)), decline = cases$decline, strong = cases$strong_decline)
    rows <- list()
    for (cohort_name in names(groups)) for (label in names(histories)) {
        chosen <- groups[[cohort_name]] & histories[[label]]
        d <- x[chosen]
        calls <- as.data.table(lapply(cases, function(flag) sum(flag[chosen])))
        rows[[paste(cohort_name, label)]] <- cbind(
            d[, .(cohort = cohort_name, development = label, genes = .N, unique_bins = uniqueN(.SD),
                  n_marked_AB = sum(marked_AB), n_marked_higher = sum(marked_AB & held),
                  n_marked_A = sum(marked_AB & in_A), n_interaction = sum(!is.na(interaction_padj))),
                .SDcols = c("chrom", "tss_bin")], calls,
            d[, .(mean_mutant = mean(adult), mean_development = mean(control_age),
                  pc1_rho_rna = if (.N > 4L) cor(adult_change, adult, method = "spearman") else NA_real_)])
    }
    rbindlist(rows)
}
summary <- summarize_starts(eligible)
corrected <- copy(eligible)
exact <- ticks[bin_id[take]]
corrected[, `:=`(flip = exact$flip, held = exact$held, in_A = exact$in_A, P13_ctrl = exact$early / 3000)]
corrected[, marked_AB := both & flip]
print(summary[development == "decline", .(cohort, genes, unique_bins, reversal, reversal_interaction)])
write_precise(summary, file.path(out, "switch_genes_summary.tsv"))
write_precise(summarize_starts(corrected), file.path(out, "switch_genes_summary_ticks.tsv"))
saveRDS(list(genes = eligible, cases = cases, groups = populations(eligible), exact_groups = populations(corrected)),
        file.path(out, "switch_tss_assignments.rds"))
write_precise(eligible, file.path(out, "switch_genes_all.tsv.gz"))

# 33j2.4  Split the seven adult controls all 35 ways ------------------------
# Compare mean log2(count + 1) for age using three controls. Pair each
# of the other four controls with its identically numbered mutant in
# the adult workbook. This differs from 33j1's log ratio of means.
book <- earlier$inputs$tables
age <- book$control_age[match(eligible$name, gene_symbol)]
adult <- book$adult[match(eligible$name, gene_symbol)]
young <- grep("^ctrl_young", names(age), value = TRUE)
controls <- grep("^ctrl", names(adult), value = TRUE)
early <- rowMeans(log2(as.matrix(age[, ..young]) + 1))
subset <- list(all = rep(TRUE, nrow(eligible)), marked_AB = eligible$marked_AB,
               higher = eligible$marked_AB & eligible$held, still_A = eligible$marked_AB & eligible$in_A,
               rest = eligible$marked_AB & !eligible$held, unmarked_AB = eligible$never & eligible$flip)
splits <- combn(controls, 3L, simplify = FALSE)
results <- rbindlist(lapply(splits, function(use) {
    reference <- sort(setdiff(controls, use), method = "radix")
    mutants <- sub("^ctrl", "mut", reference)
    mature <- sub("^ctrl", "ctrl_adult", use)
    age_effect <- rowMeans(log2(as.matrix(age[, ..mature]) + 1)) - early
    adult_effect <- rowMeans(log2(as.matrix(adult[, ..mutants]) + 1) - log2(as.matrix(adult[, ..reference]) + 1))
    rbindlist(lapply(names(subset), function(group) {
        x <- age_effect[subset[[group]]]
        y <- adult_effect[subset[[group]]]
        data.table(controls_age = paste(use, collapse = ","), cohort = group, n = length(x),
            decline = sum(x < 0), increase = sum(y > 0), both = sum(x < 0 & y > 0),
            twofold_decline = sum(x <= -1), decline_1_and_increase_half = sum(x <= -1 & y >= .5),
            rho = cor(x, y, method = "spearman"), controls_genotype = paste(reference, collapse = ","),
            mutants_genotype = paste(mutants, collapse = ","))
    }))
}))
print(results[, .(n = n[1], minimum = min(both), maximum = max(both)), by = cohort])
write_precise(results, file.path(out, "switch_genes_splits.tsv"))
cat("Saved all coding starts, nearest labels and disjoint splits in", out, "\n")
