# 33_compartments/section_33j1_locus_rna.R
# Did the nearest labels on 100 kb switch loci actually decline in controls?
# Unit  one original locus and one gene after collapsing repeated labels
# Inputs  33b parent table and five RNA tables regenerated in chapter 11
# Outputs  33_compartments/tables/{age_rna_*,switch_original_genes.tsv}
# Working directory  research/R. Rscript 33_compartments/section_33j1_locus_rna.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/switch_rna.R")
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "33_compartments/tables"
rna <- workbook_inputs("11_workbooks/tables")
values <- rna$values
age <- rna$tables$control_age
adult <- rna$tables$adult
ctrl <- grep("^ctrl", names(adult), value = TRUE)
young <- grep("^ctrl_young", names(age), value = TRUE)
mature <- grep("^ctrl_adult", names(age), value = TRUE)
mut <- grep("^mut", names(adult), value = TRUE)
stopifnot(length(young) == 5L, length(ctrl) == 7L, identical(sub("^ctrl", "ctrl_adult", ctrl), mature))

# 33j1.1  Check the orientation of the age workbook before negating it -----
# A negative value in the following summaries means a fall with age.
logratio <- log2((rowMeans(age[, ..young]) + 1) / (rowMeans(age[, ..mature]) + 1))
r <- cor(logratio, age$log2FoldChange)
cat("Control RNA age fold versus young/adult normalized counts, r =", r, "\n")
stopifnot(r > .95)
loci <- release_precision(fread(file.path(out, "original_loci_check.tsv.gz"), na.strings = "NA"))
labels <- loci[!is.na(gene) & gene != ""]
recorded <- labels[is.finite(log2FoldChange)]
recovered <- values[recorded, on = "gene", adult]
stopifnot(!anyNA(recovered), max(abs(recovered - recorded$log2FoldChange)) < 1e-6)
cat(nrow(labels), "labels,", nrow(recorded), "RNA rows and", uniqueN(recorded$gene), "RNA genes\n")
print(recorded[gene == "Pmepa1", .(chrom, b100, gene, dpc, grp, log2FoldChange, padj)])

# 33j1.2  Distinguish a repeated locus row from a distinct gene -------------
counts <- function(rows) {
    one <- rows[!duplicated(gene)]
    data.table(rna_rows = nrow(rows), up_rows = sum(is_called(rows$log2FoldChange, rows$padj)),
       unique_genes = nrow(one), up_genes = sum(is_called(one$log2FoldChange, one$padj)),
       down_genes = sum(is_called(one$log2FoldChange, one$padj, -1)),
       mean_weighted = mean(rows$log2FoldChange), mean_distinct = mean(one$log2FoldChange))
}
by_label <- c(list(all = recorded), split(recorded, recorded$grp))
original <- rbindlist(lapply(by_label, counts), idcol = "group")
print(original)
write_precise(original, file.path(out, "switch_original_genes.tsv"))

# 33j1.3  Average the relevant loci first, then assign one class per gene
# Preserve both 'ever held' and 'always held' for genes in mixed groups.
genes <- labels[, .(n = .N, chrom = chrom[1], any_held = any(grp == "held"),
               all_held = all(grp == "held"), any_lower = any(grp == "flips")), by = gene][order(gene)]
index <- match(labels$gene, genes$gene)
row <- order(index, method = "radix")
fields <- c("early","dpc","adult_mut","adult_ctrl","dTransA_KO")
sums <- group_totals(index[row], as.matrix(labels[row, ..fields]), nrow(genes))
means <- as.data.table(sums / genes$n)
setnames(means, c("early_pc","adult_pc","adult_mut","adult_ctrl","trans"))
genes <- cbind(genes, means)
genes[, pc_interaction := adult_pc - early_pc]
genes[, class := fcase(adult_pc > .2, "higher", adult_pc < 0, "lower", default = "middle")]
joined <- merge(genes, values, by = "gene", all.x = TRUE, sort = FALSE)
missing <- joined[is.na(adult)]
print(joined[, .(all_labels = .N, with_rna = sum(!is.na(adult))), by = class])
write_precise(missing, file.path(out, "age_rna_missing.tsv"))
write_precise(joined, file.path(out, "age_rna_by_gene.tsv"))
saveRDS(list(loci = loci, recorded = recorded, genes = joined, inputs = rna),
        file.path(out, "age_rna_memberships.rds"))

# 33j1.4  Repeat the sign and significance check for each RNA contrast -----
# A missing adjusted P value cannot count toward a significant call.
cohorts <- list("all adult RNA" = values, "original gene labels" = joined,
            higher = joined[class == "higher"], middle = joined[class == "middle"],
            lower = joined[class == "lower"], any_held = joined[any_held == TRUE],
            all_held = joined[all_held == TRUE], in_A = joined[adult_mut > 0],
            genotype_up = joined[is_called(adult, adult_padj)])
rna_counts <- function(data, name) {
    eligible <- is.finite(data[[name]])
    x <- data[[name]][eligible]
    q <- data[[paste0(name, "_padj")]][eligible]
    significant <- is.finite(q) & q < .05
    strong <- is.finite(q) & q < .005
    data.table(rna = name, gene_labels = nrow(data), n = length(x), mean = mean(x), median = median(x),
         negative = sum(x < 0), positive = sum(x > 0), negative_q05 = sum(x < 0 & significant),
         positive_q05 = sum(x > 0 & significant), negative_q005 = sum(x < 0 & strong),
         positive_q005 = sum(x > 0 & strong), negative_q05_half = sum(x < -.5 & significant),
         positive_q05_half = sum(x > .5 & significant))
}
stats <- rbindlist(lapply(cohorts, function(d) rbindlist(lapply(names(switch_tables),
                  function(name) rna_counts(d, name)))), idcol = "cohort")
print(stats[rna == "control_age"])
correlations <- CJ(chromatin = c("early_pc", "adult_pc", "pc_interaction", "trans"), rna = names(switch_tables))
associations <- rbindlist(lapply(seq_len(nrow(correlations)), function(i) {
    x <- joined[[correlations$chromatin[i]]]
    y <- joined[[correlations$rna[i]]]
    use <- is.finite(x) & is.finite(y)
    cbind(correlations[i], data.table(n = sum(use), spearman = cor(x[use], y[use], method = "spearman")))
}))
write_precise(stats, file.path(out, "age_rna_summary.tsv"))
write_precise(associations, file.path(out, "age_rna_correlations.tsv"))

# 33j1.5  Allocate three adult controls to age and four to genotype --------
# Here the contrast is a log ratio of arithmetic means plus one, with all
# seven mutants. Section 33j2 asks a different question with paired labels.
common <- joined[is.finite(adult) & is.finite(control_age)]
a <- age[match(common$gene, gene_symbol)]
b <- adult[match(common$gene, gene_symbol)]
scale <- rbindlist(lapply(ctrl, function(name) {
    old <- b[[name]]
    new <- a[[sub("^ctrl", "ctrl_adult", name)]]
    ratio <- new[old > 0 & new > 0] / old[old > 0 & new > 0]
    data.table(sample = name, minimum = min(ratio), maximum = max(ratio), sd = sd(ratio))
}))
stopifnot(all(scale$sd < 1e-6))
write_precise(scale, file.path(out, "age_rna_scaling.tsv"))
early_mean <- rowMeans(a[, ..young])
mut_mean <- rowMeans(b[, ..mut])
splits <- combn(ctrl, 3L, simplify = FALSE)
disjoint <- rbindlist(lapply(splits, function(use) {
    other <- setdiff(ctrl, use)
    age_names <- sub("^ctrl", "ctrl_adult", use)
    change <- log2((rowMeans(a[, ..age_names]) + 1) / (early_mean + 1))
    effect <- log2((mut_mean + 1) / (rowMeans(b[, ..other]) + 1))
    report <- function(name, eligible) {
        x <- change[eligible]
        y <- effect[eligible]
        data.table(cohort = name, ctrl_dev = paste(use, collapse = ","), ctrl_genotype = paste(other, collapse = ","),
              n = sum(eligible), decreasing = sum(x < 0), up_mutant = sum(y > 0),
              decreasing_up_mutant = sum(x < 0 & y > 0), rho_dev_genotype = cor(x, y, method = "spearman"),
              rho_dev_PC1 = cor(x, common$adult_pc[eligible], method = "spearman"))
    }
    rbind(report("all", rep(TRUE, nrow(common))), report("higher", common$class == "higher"))
}))
print(disjoint[, .(minimum = min(decreasing_up_mutant), maximum = max(decreasing_up_mutant)), by = cohort])
write_precise(disjoint, file.path(out, "age_rna_disjoint.tsv"))
cat("Saved locus, label and adult-control comparisons in", out, "\n")
