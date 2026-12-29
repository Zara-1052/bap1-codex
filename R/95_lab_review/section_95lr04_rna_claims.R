# 95_lab_review/section_95lr04_rna_claims.R
# Does the number of RNA discoveries establish a stronger adult effect?
# Unit: a gene in the adult workbook or a fitted age interaction, and an
# equal-size subset of mice in the detection comparison.
# Inputs: 11a workbook table, 10d joint models, 10f equal-size refits.
# Outputs: tables/tet_workbook.tsv, equal_sizes.tsv, interaction_hits.tsv.
# Working directory: research/R
# Rscript 95_lab_review/section_95lr04_rna_claims.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
rna <- "10_rna/tables"
out <- "95_lab_review/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
workbook <- read.delim("11_workbooks/tables/adult_genes.tsv")
equal <- read.delim("10_rna/equal_samples/equal_n.tsv")
selection <- c("Tet1", "Tet2", "Tet3")
q_cut <- .05

# 1. Check the actual direction in the adult workbook. These adjusted
# probabilities belong to the original family, not a three-gene retest.
tet <- workbook %>% filter(gene_symbol %in% selection) %>%
    select(gene_symbol, log2FoldChange, padj) %>% arrange(match(gene_symbol, selection))
if (!identical(tet$gene_symbol, selection)) {print(tet); stop("Check workbook identity")}
print(tet)
write_precise(tet, file.path(out, "tet_workbook.tsv"))

# 2. Compare discovery counts using the same group size. Keep the
# significance test against 1.5-fold separate from filtering on its point
# estimate. The 21 adult subsets share animals.
fits <- equal %>% filter(model == "adjusted", scope == "standard", per_group == 5L)
early <- fits %>% filter(id == "early") %>% select(criterion, early = n, early_family = valid_q)
subsets <- fits %>% filter(startsWith(id, "adult_")) %>%
    inner_join(early, by = "criterion", relationship = "many-to-one") %>%
    select(id, criterion, early, early_family, adult = n, adult_family = valid_q) %>%
    mutate(higher = adult > early)
excluded <- anti_join(fits, subsets, by = c("id", "criterion")) %>% filter(id != "early")
if (nrow(excluded)) { print(head(excluded)); stop("Missing matched early criterion") }
stopifnot(!anyDuplicated(subsets[c("id","criterion")]))
print(subsets %>% group_by(criterion, early) %>%
    summarise(minimum = min(adult), maximum = max(adult), larger = sum(higher),
              subsets = n(), .groups = "drop"))
write_precise(subsets, file.path(out, "equal_sizes.tsv"))

# 3. Discoveries in two independent tests do not directly compare ages.
# Restrict to genes passing the adjusted interaction test and compare
# magnitudes of the corresponding two coefficients on their log2 scale.
joint <- function(effect) {
    read.delim(file.path(rna, paste0("salmon_joint_adjusted_", effect, ".tsv"))) %>%
        select(gene_id, gene_symbol, log2FoldChange, padj)
}
all_interactions <- joint("genotype_age_interaction")
hits <- all_interactions %>% filter(!is.na(padj), padj < q_cut) %>%
    rename(interaction = log2FoldChange)
early_fit <- joint("early_genotype") %>% select(gene_id, young = log2FoldChange)
adult_fit <- joint("adult_genotype") %>% select(gene_id, adult = log2FoldChange)
ages <- hits %>% left_join(early_fit, by = "gene_id", relationship = "one-to-one") %>%
    left_join(adult_fit, by = "gene_id", relationship = "one-to-one") %>%
    mutate(larger_early = abs(young) > abs(adult), opposite_signs = young * adult < 0)
bad <- filter(ages, !is.finite(young) | !is.finite(adult) | abs(interaction - (adult - young)) > 1e-8)
if (nrow(bad)) { print(head(bad)); stop("Check the age-specific terms") }
cat(nrow(ages), "significant interactions among", sum(!is.na(all_interactions$padj)), "adjusted tests\n")
print(count(ages, larger_early, opposite_signs))
print(head(filter(ages, larger_early)))
write_precise(ages, file.path(out, "interaction_hits.tsv"))
cat("Saved the three RNA comparisons in", out, "\n")
