# 32_promoters/section_32o2_abc_components.R
# How much of the association with RNA remains after restoring omitted measurements?
# Unit  one gene, summing all qualifying selected element-gene pairs
# Inputs  32o1 historical and repaired links, RNA adjustment and promoter classes
# Outputs  32_promoters/tables/abc/abc_{components.tsv,gene_scores.tsv.gz,sign_changes.tsv}
# Working directory  research/R. Rscript 32_promoters/section_32o2_abc_components.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/abc_pairs.R")
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "32_promoters/tables/abc"
original <- readRDS(file.path(out, "source.rds"))
restored <- readRDS(file.path(out, "repaired.rds"))
source <- original[!is.na(log2FC)]
fixed <- restored[!is.na(log2FC)]
distal <- fixed[distance >= 20000 & class != "promoter"]
panels <- list(source = source, restored = fixed, both_eligible = fixed[source_missing == FALSE],
               other_promoters = fixed[class == "promoter"], nonpromoter = fixed[class != "promoter"],
               inside_20kb = fixed[distance < 20000L], beyond_20kb = fixed[distance >= 20000L],
               distal_nonpromoter = distal, distal_strict = distal[primary & away_tss],
               distal_positive_contact_both = distal[hic_contact_WT > 0 & hic_contact_KO > 0])

# 32o2.1  Summing repeated elements and normalizing within target genes
# answer different questions. A pair absent from this selected union
# cannot be recovered by summing the eligible pairs that remain.
gene_components <- function(pairs) {
    keys <- sort(unique(pairs$TargetGene), method = "radix")
    index <- match(pairs$TargetGene, keys)
    first <- match(keys, pairs$TargetGene)
    stopifnot(all(pairs$log2FC == pairs$log2FC[first[index]]))
    order <- base::order(index, method = "radix")
    aggregate <- group_totals(index[order], as.matrix(pairs[order, ..score_names]), length(keys))
    data.table(TargetGene = keys, as.data.table(aggregate), lfc = pairs$log2FC[first], pairs = tabulate(index, length(keys)))
}
print(fixed[TargetGene == fixed$TargetGene[1L], .(TargetGene, chr, start, end, dAC, dABC, restored_genotype)])
models <- gene_tables <- list()
for (model in names(panels)) {
    x <- panels[[model]]
    for (label in c("all RNA", "RNA padj<0.05")) {
        links <- if (label == "all RNA") x else x[padj < .05]
        genes <- gene_components(links)
        if (label == "all RNA") gene_tables[[model]] <- genes
        correlations <- vapply(score_names, function(field) cor(genes[[field]], genes$lfc, method = "spearman"), 0)
        models[[paste(model, label)]] <- data.table(model, subset = label, n_genes = nrow(genes),
                    n_pairs = nrow(links), as.data.table(as.list(correlations)))
    }
}
ranks <- rbindlist(models)
print(ranks[subset == "all RNA", .(model, n_genes, n_pairs, dA, dC, dAC, dABC, linear_dA)])
write_precise(ranks, file.path(out, "abc_components.tsv"))
published <- rbindlist(gene_tables[c("source","restored","distal_nonpromoter")], idcol = "model")
write_precise(published, file.path(out, "abc_gene_scores.tsv.gz"))
saveRDS(gene_tables, file.path(out, "all_gene_scores.rds"))

# 32o2.2  Track the same genes through sign changes in four summaries -------
stopifnot(identical(gene_tables$source$TargetGene, gene_tables$restored$TargetGene))
reversals <- rbindlist(lapply(c("dABC","dAC","dA","dC"), function(measure) {
    before <- gene_tables$source[[measure]]
    after <- gene_tables$restored[[measure]]
    data.table(TargetGene = gene_tables$source$TargetGene, measure, before, after, reversed = before * after < 0)
}))
print(reversals[, .(reversals = sum(reversed)), by = measure])
write_precise(reversals, file.path(out, "abc_sign_changes.tsv"))
cat("Saved gene-level sums, sign decisions and RNA associations in", out, "\n")
