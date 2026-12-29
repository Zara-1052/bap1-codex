# 66_noncg/section_66f5_independent_selectors.R
# Do pilot signals recover shifts ranked only from female deep EM-seq samples?
# Unit  a gene selected by its deep CA change and measured by each pilot assay
# Inputs  66f4 gene panel and 66e3 measured triplet counts
# Outputs  66_noncg/tables/pilot_splits.tsv and pilot_split_genes.rds
# Working directory  research/R. Rscript 66_noncg/section_66f5_independent_selectors.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
panel <- readRDS(file.path(out, "deep_panel.rds"))
meta <- panel$meta
gene <- panel$genes
ca <- panel$rates$CA
pilot <- read_pilot_core(gene$row)
contexts <- c("CA","CAC","CAother","CTC","CC")

# 66f5.1  Selectors change which libraries rank genes. No pilot readout
# enters this step. The complete, male-only and suffix tests reuse donors.
selectors <- list(all = 1:8, M = which(meta$sex == "M"), F = which(meta$sex == "F"),
             suffix1 = which(meta$suffix == 1L), suffix2 = which(meta$suffix == 2L),
             omit_deep = c(1:5,8L))
for (i in 1:8) selectors[[paste0("omit_",meta$sample_id[i])]] <- setdiff(1:8,i)
rank_ca <- function(ids, selected) {
    # Use ordinary double precision with equal weight per contributing library.
    difference <- function(chosen) Reduce("+", lapply(chosen, function(i) ca[,i])) / length(chosen)
    value <- difference(ids[meta$genotype[ids] == "mut"]) - difference(ids[meta$genotype[ids] == "ctrl"])
    score <- rank(value[selected], ties.method = "average") / sum(selected)
    list(low = which(selected)[score <= .10], high = which(selected)[score > .90], value = value)
}
example <- rank_ca(selectors$F, panel$groups$long_clean)
print(gene[example$high[1:3], .(gene_id, gene_name, width, CA_d_raw)])
print(meta[selectors$F, .(sample_id, library, genotype, sex)])

# 66f5.2  Sum measured sites within high and low genes for each library -----
# Keep a second per-gene comparison with no pooling across genes. A
# per-gene effect requires coverage in all four mice for that assay.
measurements <- setNames(lapply(contexts, function(context) {
    n <- sum_context(pilot$n, context)
    m <- sum_context(pilot$m, context)
    list(n = n, m = m, delta = pilot_effect(protected_percent(n, m)))
}), contexts)
pilot_separation <- function(x, selection, use, method) {
    percentage <- function(rows) protected_percent(colSums(x$n[rows, ]), colSums(x$m[rows, ]))
    high <- percentage(selection$high)
    low <- percentage(selection$low)
    j <- match(method, pilot_methods)
    columns <- (j - 1L) * 4L + 1:4
    by_mouse <- (high - low)[columns]
    a <- selection$value
    b <- x$delta[, j]
    observed <- use & is.finite(b)
    beta <- cov(a[observed], b[observed]) / var(a[observed])
    estimate <- function(v) mean(v[columns[3:4]]) - mean(v[columns[1:2]])
    result <- data.table(method, n_common = sum(observed),
             rho = cor(a[observed], b[observed], method = "spearman"), slope = beta,
             high_d_pp = estimate(high), low_d_pp = estimate(low),
             high_vs_low_pp = mean(by_mouse[3:4]) - mean(by_mouse[1:2]),
             min_pair_difference = min(by_mouse[3:4]) - max(by_mouse[1:2]))
    names <- paste0("high_minus_low_", sub(".*_", "", pilot_mice))
    result[, (names) := as.list(by_mouse)]
    result
}
estimates <- assignments <- list()
for (name in c("long_clean","long","all")) {
    use <- panel$groups[[name]]
    for (label in names(selectors)) {
        ids <- selectors[[label]]
        selection <- rank_ca(ids, use)
        key <- paste(name,label)
        assignments[[key]] <- list(sample_id = meta$sample_id[ids],
                      low = gene$gene_id[selection$low], high = gene$gene_id[selection$high])
        profile <- data.table(subset = name, selector = label, selector_libraries = paste(meta$sample_id[ids], collapse = ","),
                         n_select = sum(use), rho_with_complete = cor(selection$value[use], gene$CA_d_raw[use],
                         method = "spearman"), n_high = length(selection$high), n_low = length(selection$low),
                         mean_high = mean(selection$value[selection$high]), mean_low = mean(selection$value[selection$low]))
        for (context in contexts) for (method in pilot_methods) {
            values <- pilot_separation(measurements[[context]], selection, use, method)
            estimates[[paste(key, context, method)]] <- cbind(profile, context, values)
        }
    }
}
comparisons <- rbindlist(estimates)
print(comparisons[subset == "long_clean" & selector == "F", .(context, method, n_common, rho, high_vs_low_pp, min_pair_difference)])
write_precise(comparisons, file.path(out, "pilot_splits.tsv"))
saveRDS(assignments, file.path(out, "pilot_split_genes.rds"))
cat("Saved high and low memberships and every pilot chemistry test in", out, "\n")
