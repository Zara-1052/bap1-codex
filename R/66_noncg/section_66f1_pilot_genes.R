# 66_noncg/section_66f1_pilot_genes.R
# Do the pilot assays recover the deep CA shifts, even within long genes?
# Unit  a gene with observations in all four pilot libraries of one chemistry
# Inputs  66c equal-library rates, 66e1 windows and 66e3 core observations
# Outputs  66_noncg/tables/{pilot_genes.tsv.gz,pilot_gene_correlations.tsv,
#          pilot_gene_profiles.rds}
# Working directory  research/R. Rscript 66_noncg/section_66f1_pilot_genes.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_measurements.R")
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
d <- fread(file.path(out,"pilot_regions.tsv.gz"), na.strings = "NA")
genes <- d[feature == "gene"]
labels <- c("gene_id","gene_length","analysis","CA_d_raw","CA_d_ols_lambda","CA_edger_logFC","CA_edger_fdr",
            "CA_d_quantile","CA_ctrl","CA_mut","CH_edger_logFC","CH_edger_fdr","CY_d_raw","excess_d_raw")
deep <- as.data.table(tsv_decimal(file.path(out,"deep_gene.tsv.gz"), labels))
contexts <- c("CA","CAC","CAother","CY","CC","CT","CH")
measures <- c("CA_d_raw","CA_edger_logFC","CA_d_quantile","CH_edger_logFC","CY_d_raw","excess_d_raw")

# 66f1.1  Preserve the pilot interval order and the versioned gene key -----
# The clean long set excludes genes overlapping another coding gene and
# the mm10 v2 blacklist in addition to 66a's joint coverage and Cre filter.
stopifnot(!anyDuplicated(genes$gene_id), !anyDuplicated(deep$gene_id))
gene <- merge(genes, deep, by = "gene_id", all.x = TRUE, sort = FALSE)
stopifnot(identical(gene$row, genes$row), !anyNA(gene$analysis), all(gene$gene_length == gene$width))
groups <- with(gene, list(eligible = analysis, long = analysis & width >= 50000,
    long_clean = analysis & width >= 50000 & n_same == 0L & !black,
    mid = analysis & width >= 10000 & width < 50000, short = analysis & width < 10000))
print(vapply(groups, sum, 1L))
core <- read_pilot_core(gene$row)
n_ca <- sum_context(core$n, "CA")
m_ca <- sum_context(core$m, "CA")
print(protected_percent(n_ca,m_ca)[gene$gene_name == "Xkr4", ])

# 66f1.2  Use the two pilots per genotype. Missing measurements remain
# missing, so the denominator for an assay can differ by sequence context.
correlations <- list()
for (context in contexts) {
    n <- sum_context(core$n, context)
    m <- sum_context(core$m, context)
    change <- pilot_effect(protected_percent(n,m))
    for (j in seq_along(pilot_methods)) {
        method <- pilot_methods[j]
        columns <- 4L * (j - 1L) + 1:4
        minimum <- matrixStats::rowMins(n[,columns])
        delta <- change[,j]
        fields <- paste(method, context, c("min_n","delta"), sep = "_")
        gene[, (fields) := .(minimum, delta)]
        stopifnot(all(is.finite(delta) == (minimum > 0L)))
        for (group in names(groups)) {
            take <- groups[[group]] & is.finite(delta)
            effects <- delta[take]
            for (field in measures) {
                x <- gene[[field]][take]
                # Pilot percentage-point change per unit of the specified
                # deep selector. Only the raw deep shifts are in pp too.
                slope <- cov(x, effects) / var(x)
                correlations[[paste(context,method,group,field)]] <- data.table(context, method, subset = group,
                    selection = field, n = sum(take), n_available = sum(groups[[group]]),
                    median_min_n = median(minimum[take]), pearson = cor(x, effects),
                    rho = cor(x, effects, method = "spearman"), beta = slope,
                    mean_delta = mean(effects), median_delta = median(effects))
            }
        }
    }
}
tab <- rbindlist(correlations)
print(tab[selection == "CA_d_raw" & context == "CA"])
write_precise(gene, file.path(out,"pilot_genes.tsv.gz"), digits = 10L)
write_precise(tab, file.path(out,"pilot_gene_correlations.tsv"))
saveRDS(list(genes = gene, groups = groups), file.path(out,"pilot_gene_profiles.rds"))
cat("Saved complete gene profiles and", nrow(tab), "chemistry comparisons in", out, "\n")
