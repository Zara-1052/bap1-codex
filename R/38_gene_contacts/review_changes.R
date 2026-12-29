# 38_gene_contacts/review_changes.R
# General functions for direct full-precision measurements in 38l–n.
# A row is a region. Within each age the first columns are control pools
# F1, F2, M1, M2 and the last four are the corresponding mutant pools.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")

paired_fields <- function(d, prefix = "", offset = 0L) {
    m <- function(mark) as.matrix(d[, paste0(prefix, mark, offset + 0:7), with = FALSE])
    list(M = m("M"), H = m("H"), T = m("T"))
}

# This check uses M/S to construct both shares. Keep the two symmetric
# decompositions. A missing denominator is confined to the share terms.
chemical_changes <- function(measured) {
    s <- measured$M + measured$H
    stopifnot(all(measured$T >= s - 1e-7))
    m_share <- measured$M / s
    m_share[s <= 0] <- NA_real_
    values <- c(measured, list(S = s, F = 100 * (1 - m_share)))
    differences <- lapply(values, function(x) x[, 5:8] - x[, 1:4])
    half <- (m_share[, 1:4] + m_share[, 5:8]) / 2
    differences$amount <- half * differences$S
    differences$composition <- (m_share[, 5:8] - m_share[, 1:4]) * (s[, 5:8] + s[, 1:4]) / 2
    differences$H_amount <- (1 - half) * differences$S
    differences$H_composition <- -differences$composition
    stopifnot(max(abs(differences$M - differences$amount - differences$composition), na.rm = TRUE) < 1e-10,
              max(abs(differences$H - differences$H_amount - differences$H_composition), na.rm = TRUE) < 1e-10)
    differences
}

same_genes <- function(d) {
    first <- d[arm == "inside"][order(gene)]
    second <- d[arm == "rest"][order(gene)]
    stopifnot(!anyDuplicated(first$gene), identical(first$gene, second$gene),
              identical(first$gene_id, second$gene_id))
    list(inside = first, rest = second)
}
# A zero-centered difference can fall on either side of a sign threshold.
# Use the original double-precision order for two or four observations.
pool_mean <- function(values) Reduce("+", as.data.frame(values)) / ncol(values)
complete_values <- function(x) rowSums(!is.finite(x)) == 0L
genome_mean <- function(y, chromosome) {
    genomic_interval(c(mean(y), vapply(autosomes, function(ch) mean(y[chromosome != ch]), numeric(1))))
}
rho <- function(x, y) cor(x, y, method = "spearman")
