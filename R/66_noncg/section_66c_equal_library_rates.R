# 66_noncg/section_66c_equal_library_rates.R
# Does the direction of the average CA response depend on conversion adjustment?
# Unit  a gene-level percentage in each of the eight deep EM-seq libraries
# Inputs  66a1 metadata and 66a2 rates, 66b1 reconstructed CH and CA tests
# Outputs  66_noncg/tables/deep_gene.tsv.gz, deep_sample_summary.tsv,
#          deep_transformations.rds and deep_equal_gene.rds
# Working directory  research/R. Rscript 66_noncg/section_66c_equal_library_rates.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
meta <- readRDS(file.path(out, "deep_meta_exact.rds"))
data <- readRDS(file.path(out, "deep_observations.rds"))
genes <- copy(data$genes)
selected <- genes$analysis
contexts <- c("CH", "CA", "CY", "excess")
stopifnot(identical(meta$genotype, rep(c("ctrl","mut"), each = 4L)))

# 66c.1  Inspect the raw contrast at a gene, retaining equal library weight
# CH and CA fractions use read coverage within each gene. The following
# group averages give a high-depth library and a low-depth library equal weight.
control_mean <- function(x) (x[, 1] + x[, 2] + x[, 3] + x[, 4]) / 4
mutant_mean <- function(x) (x[, 5] + x[, 6] + x[, 7] + x[, 8]) / 4
contrast <- function(x) mutant_mean(x) - control_mean(x)
example <- which(genes$gene_name == "Xkr4")
ca <- data$rates$CA
print(data.table(sample = meta$sample_id, CA_percent = ca[example, ], lambda_percent = 100 * meta$lambda_ca_rate))
cat("Xkr4 mutant minus control CA,", contrast(ca)[example], "percentage points\n")

# 66c.2  A covariate, direct subtraction and rank normalization estimate
# different quantities. Fit a linear percentage-point coefficient on
# genotype, sex and the context-matched lambda control in the same units.
adjust_rates <- function(context, y) {
    stopifnot(identical(colnames(y), meta$sample_id), all(is.finite(y[selected, ])))
    fp <- 100 * if (context == "excess") meta$lambda_ca_rate - meta$lambda_cy_rate else
                      meta[[paste0("lambda_", tolower(context), "_rate")]]
    design <- cbind(intercept = 1, mutant = as.integer(meta$genotype == "mut"),
                    male = as.integer(meta$sex == "M"), lambda = fp)
    stopifnot(qr(design)$rank == 4L)
    genotype_weights <- qr.solve(design, diag(8L))["mutant", ]
    median <- matrixStats::colMedians(y[selected, ])
    quartiles <- matrixStats::colQuantiles(y[selected, ], probs = c(.25,.75))
    centered <- sweep(y, 2L, median)
    spread <- quartiles[, 2] - quartiles[, 1]
    stopifnot(min(spread) > 0)
    scaled <- sweep(centered, 2L, spread, "/")
    ranked <- matrix(NA_real_, nrow(y), ncol(y))
    ranked[selected, ] <- apply(y[selected, ], 2L, rank, ties.method = "average") / sum(selected)
    summary <- data.table(ctrl = control_mean(y), mut = mutant_mean(y), d_raw = contrast(y),
        d_ols_lambda = as.vector(y %*% genotype_weights), d_subtract_lambda = contrast(sweep(y, 2L, fp)),
        d_median_centered = contrast(centered), d_iqr_scaled = contrast(scaled), d_quantile = contrast(ranked))

    # Sensitivity only. Transfer the reported CpG protection rate to CH
    # as a hypothetical upper anchor. The pUC19 anomaly limits this use.
    if (context != "excess") {
        anchor <- meta$puc19_cpg_rate * 100
        scenario <- 100 * sweep(y, 2L, fp)
        summary[, d_puc19_scenario := contrast(sweep(scenario, 2L, anchor - fp, "/"))]
    }
    setnames(summary, paste(context, names(summary), sep = "_"))
    mu <- colMeans(y[selected, ])
    sd_population <- sqrt(colMeans(sweep(y[selected, ], 2L, mu)^2))
    sample_summary <- data.table(sample_id = meta$sample_id, context = context, n = sum(selected),
        raw_mean = mu, raw_median = median, raw_sd = sd_population, q25 = quartiles[, 1], q75 = quartiles[, 2],
        lambda_rate = fp, subtract_lambda_mean = mu - fp, puc19_CpG = 100 * meta$puc19_cpg_rate)
    list(summary = summary, samples = sample_summary, design = design, weights = genotype_weights)
}
comparisons <- lapply(contexts, function(name) adjust_rates(name, data$rates[[name]]))
names(comparisons) <- contexts
for (context in contexts) genes <- cbind(genes, comparisons[[context]]$summary)
library_summary <- rbindlist(lapply(comparisons, "[[", "samples"))
print(library_summary[context == "CA"])
saveRDS(comparisons, file.path(out, "deep_transformations.rds"))

# 66c.3  Link independently reconstructed laboratory calls by versioned ID
# The QL log-fold coefficient and the raw percentage-point difference
# have different units. Keep both for the later pilot comparisons.
for (name in c("CH","CA")) {
    lab <- fread(file.path(out, "lab", paste0(name,"_differential.tsv.gz")))
    i <- match(genes$gene_id, lab$gene_id)
    stopifnot(!anyDuplicated(lab$gene_id), all(!is.na(i) == genes[[paste0(name, "_pass")]]))
    fields <- paste0(name, c("_edger_logFC","_edger_fdr"))
    genes[, (fields) := lab[i, .(edger_logFC, edger_fdr)]]
}
print(genes[gene_name == "Xkr4", .(gene_id, CA_d_raw, CA_d_ols_lambda, CA_d_subtract_lambda,
                          CA_d_quantile, CA_edger_logFC, CA_edger_fdr)])
saveRDS(genes, file.path(out, "deep_equal_gene.rds"))
write_precise(genes, file.path(out, "deep_gene.tsv.gz"), digits = 12L)
write_precise(library_summary, file.path(out, "deep_sample_summary.tsv"))
cat("Saved equal-library rates, design matrices and gene calls in", out, "\n")
