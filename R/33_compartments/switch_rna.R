# RNA workbooks and genotype-by-age fits from chapter 11.
# Match the historical symbol-based releases exactly. Use stable IDs in
# the separate TEtranscripts comparison, which supplies them directly.
source("shared/decimal_input.R")
source("shared/precision.R")
switch_tables <- c(adult = "adult_genes", young = "p12_tads_genes", control_age = "young_vs_adult_ctrl_genes",
                   interaction = "p12_tads_recovered_joint_genotype_age_interaction",
                   alternate = "p12_early_modality_recovered_joint_genotype_age_interaction")
read_rna_table <- function(path, key = "gene_symbol") {
    rows <- as.data.table(tsv_decimal(path))
    if (anyDuplicated(rows, by = key)) {
        print(rows[duplicated(rows, by = key)][1]); stop("Ambiguous RNA key in ", path)
    }
    rows
}
workbook_inputs <- function(directory) {
    tables <- lapply(switch_tables, function(file) read_rna_table(file.path(directory, paste0(file, ".tsv"))))
    values <- data.table(gene = tables$adult$gene_symbol)
    for (name in names(tables)) {
        q <- tables[[name]]
        i <- match(values$gene, q$gene_symbol)
        # The developmental workbook reports young over adult. Reorient
        # only this contrast to adult over young for the decline criterion.
        direction <- if (name == "control_age") -1 else 1
        fields <- c(name, paste0(name, c("_padj", "_mean")))
        values[, (fields) := .(direction * q$log2FoldChange[i], q$padj[i], q$baseMean[i])]
    }
    list(values = values, tables = tables)
}

# Recreate the original ten-digit TSV boundary before applying any rank
# or sign test that originally followed a reload. The caller also keeps
# the full-precision measurements for inspection and alternative analyses.
release_precision <- function(values) {
    x <- copy(values)
    for (name in names(x)[vapply(x, is.double, TRUE)]) {
        rounded <- x[[name]]
        observed <- is.finite(rounded)
        rounded[observed] <- as.numeric(sprintf("%.10g", rounded[observed]))
        set(x, j = name, value = rounded)
    }
    x
}
is_called <- function(effect, q, direction = 1, cutoff = .05) {
    is.finite(effect) & is.finite(q) & q < cutoff & effect * direction > 0
}
rna_groups <- function(d) {
    up <- is_called(d$adult, d$adult_padj)
    down <- is_called(d$adult, d$adult_padj, -1)
    decline <- is_called(d$control_age, d$control_age_padj, -1)
    interaction <- is_called(d$interaction, d$interaction_padj)
    list(up = up, down = down, decline = decline, strong_decline = decline & d$control_age <= -1,
         any_decline = d$control_age < 0, reversal = decline & up, interaction_positive = interaction,
         reversal_interaction = decline & up & interaction, lower = decline & down)
}
