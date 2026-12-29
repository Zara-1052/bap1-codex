# 38_gene_contacts/section_38l4_CA_and_CG.R
# Does a gene's CA response track total CG or its typed composition?
# Unit  one isolated long coding gene, with independent evaluation pools
# Inputs  38l1 spans, 38a donor order, eight CH and eight CA tables,
#         66 deep EM metadata and CAC measurements
# Outputs  tables/decomposition.tsv, ca.tsv, ca_inputs.rds, split_review.tsv,
#          ca_counts.tsv.gz and ca_libraries.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38l4_CA_and_CG.R
#
# This is an independent check of the whole-span chemistry comparison.
# It uses regional count sums. In 38k and 38l2 we compared individual
# CpGs in separate parts of these same genes, with equal weight per site.

source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
regions <- readRDS(file.path(out, "reviewed_spans.rds"))
pools <- fread(file.path(out, "libraries.tsv"))[stage == "adult"]
bridge <- fread("01_measurements/tables/deep_EM_evoC.tsv")
em <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "emseq-repo/results")
noncg <- "66_noncg/tables"
if (!file.exists(file.path(noncg, "deep_gene.tsv.gz"))) stop("Run the deep EM summary in 66c first")
cat("Gene flags, library controls and edgeR estimates from", noncg, "\n")
deep <- fread(file.path(noncg, "deep_gene.tsv.gz"))
meta <- fread(file.path(noncg, "deep_meta.tsv"))
interval_file <- "66_noncg/tables/combined_intervals.rds"
if (!file.exists(interval_file)) stop("Run 66l2 to calculate the combined CAC intervals")
cat("CAC measurements from", interval_file, "\n")
ids <- pools$sample_id
samples <- bridge[match(ids, sample), em_sample]
stopifnot(identical(samples, paste0(rep(c("ctrl_", "mut_"), each = 4L), rep(c("F1", "F2", "M1", "M2"), 2))))
metrics <- c("M", "H", "T", "F", "amount", "composition")

# 38l.11  Recover both chemical contributions from the methylated share ------
# Restrict to defined shares only after forming each population. Matching
# the definition requires positive typed counts in all eight adult pools.
profiles <- split_checks <- list()
for (kind in c("genes", "peaks")) {
    x <- regions[[kind]][eligible == TRUE]
    columns <- function(name) as.matrix(x[, paste0(ids, "_", name), with = FALSE])
    n <- columns("total_c")
    measured <- list(M = 100 * columns("mc") / n, H = 100 * columns("hmc") / n, T = 100 * columns("modc") / n)
    known <- rowSums(measured$M + measured$H > 0) == 8L
    result <- chemical_changes(measured)
    groups <- list(all = rep(TRUE, nrow(x)), all_clean = x$clear)
    if (kind == "genes") {
        width <- x$end - x$start
        groups$short <- width < 10000L & x$clear
        groups$long <- width >= 50000L & x$clear
        groups$long_clear <- width >= 50000L & x$keep
        long <- groups$long_clear & known
        genes <- x[long, .(gene_id, chrom, start, end)]
        observed <- lapply(result, function(v) v[long, ])
    } else {
        for (status in c("Up", "Down", "Invariant")) {
            groups[[status]] <- x$Annotation == paste0("K119ub_", status) & x$clear
        }
    }
    for (label in names(groups)) {
        ok <- groups[[label]] & known
        for (metric in names(result)) {
            delta <- result[[metric]][ok, ]
            per_pool <- colMeans(delta)
            product <- pool_mean(delta[, c(1, 3)]) * pool_mean(delta[, c(2, 4)])
            profiles[[paste(kind, label, metric)]] <- data.table(unit = kind, group = label,
                before = sum(groups[[label]]), n = sum(ok), metric = metric, mean = mean(per_pool),
                batch_product = mean(product), F1 = per_pool[1], F2 = per_pool[2], M1 = per_pool[3], M2 = per_pool[4])
        }
        # Define a rise in M and fall in H in one sex or batch. Measure
        # the effect in the other sex or batch, without reselecting it.
        if (label == "all") next
        for (split in c("batch", "sex")) {
            one <- if (split == "batch") c(1, 3) else 1:2
            for (train in list(one, setdiff(1:4, one))) for (limit in c(0, 1)) {
                test <- setdiff(1:4, train)
                selected <- ok & pool_mean(result$M[, train]) > limit & pool_mean(result$H[, train]) < -limit
                marker <- paste(train - 1L, collapse = ",")
                for (metric in c("M", "H", "S", "T", "F", "amount", "composition")) {
                    delta <- pool_mean(result[[metric]][selected, test])
                    split_checks[[paste(kind, label, split, marker, limit, metric)]] <-
                        data.table(unit = kind, group = label, selection = split, training = marker,
                                   minimum = limit, n = sum(selected), tested = sum(ok), metric = metric, mean = mean(delta))
                }
            }
        }
    }
}
write_precise(rbindlist(profiles), file.path(out, "decomposition.tsv"))
write_precise(rbindlist(split_checks), file.path(out, "split_review.tsv"))
cat(nrow(genes), "long isolated gene bodies with defined share\n")

# 38l.12  Read each CA count from the laboratory aggregates -----------------
# CA is one subset of CH. Alignment is by versioned gene ID and checked
# against the exact genomic spans before calculating percentages.
gene_info <- deep[match(genes$gene_id, gene_id)]
stopifnot(all(gene_info$analysis), all(gene_info$chr == genes$chrom),
          all(gene_info$start == genes$start), all(gene_info$end == genes$end))
raw <- list()
values <- matrix(NA_real_, nrow(genes), length(samples), dimnames = list(NULL, samples))
for (id in samples) for (context in c("CH", "CA")) {
    root <- if (context == "CA") file.path(em, "ca") else em
    path <- file.path(root, "02_aggregate/aggregated", paste0(id, "_genebody_mch.tsv"))
    x <- fread(path)
    stopifnot(!anyDuplicated(x$gene_id))
    raw[[paste(id, context)]] <- x[, .(gene_id, sample_id = id, context,
                                       meth_reads, total_coverage, n_ch_sites)]
    use <- x[match(genes$gene_id, gene_id)]
    stopifnot(all(use$chr == genes$chrom), all(use$start == genes$start), all(use$end == genes$end))
    if (context == "CA") values[, id] <- 100 * use$meth_reads / use$total_coverage
}
fwrite(rbindlist(raw), file.path(out, "ca_counts.tsv.gz"), sep = "\t")
stopifnot(all(is.finite(values)))
ca <- values[, 5:8] - values[, 1:4]

# 38l.13  Compare raw and lambda-adjusted CA in the same eight pools --------
# Model CA percentage points as a function of genotype, sex and lambda
# conversion background. The genotype coefficient estimates mutant minus
# control conditional on those terms.
library_info <- meta[match(samples, sample_id)]
library_info[, lambda := lambda_ca_meth / lambda_ca_cov]
library_info[, mutant := as.integer(genotype == "mut")]
library_info[, male := as.integer(sex == "M")]
design <- model.matrix(~ mutant + male + lambda, library_info)
fit <- lm.fit(design, t(values))
stopifnot(fit$rank == 4L)
adjusted <- fit$coefficients["mutant", ]
write_precise(cbind(library_info[, .(sample_id, lambda_ca_meth, lambda_ca_cov)], as.data.table(design)),
              file.path(out, "ca_libraries.tsv"))
# CAC here uses the previously assembled interval measurement. Its site
# denominator is different from the library's total CA read coverage.
intervals <- as.data.table(readRDS(interval_file))
intervals <- intervals[feature == "gene"]
setnames(intervals, "chr", "chrom")
stopifnot(!anyDuplicated(intervals, by = c("chrom", "start", "end")))
cac <- intervals[genes, on = .(chrom, start, end)]
cac_change <- 100 * (cac$CAC_mut - cac$CAC_ctrl) / cac$CAC_n
stopifnot(all(is.finite(cac_change)))

# 38l.14  Test CA and CG on opposite donor groups ---------------------------
# Four split predictors use disjoint donors on the evaluation side. Four
# others reuse the same pools and give sensitivity estimates on all genes.
predictions <- list(female = pool_mean(ca[, 1:2]), male = pool_mean(ca[, 3:4]),
    batch1 = pool_mean(ca[, c(1, 3)]), batch2 = pool_mean(ca[, c(2, 4)]),
    CA_d_raw = pool_mean(ca), CA_d_ols_lambda = adjusted, CA_edger_logFC = gene_info$CA_edger_logFC, CAC = cac_change)
evaluation <- c("male", "female", "batch2", "batch1", rep("all", 4))
test_columns <- list(male = 3:4, female = 1:2, batch2 = c(2, 4), batch1 = c(1, 3), all = 1:4)
estimates <- omissions <- list()
for (k in seq_along(predictions)) {
    label <- names(predictions)[k]
    columns <- test_columns[[evaluation[k]]]
    predictor <- predictions[[k]]
    association <- function(use) vapply(metrics, function(metric) {
        response <- pool_mean(observed[[metric]][use, columns])
        rho(predictor[use], response)
    }, numeric(1))
    full <- association(rep(TRUE, nrow(genes)))
    dropped <- vapply(autosomes, function(ch) association(genes$chrom != ch), numeric(length(metrics)))
    values <- cbind(full, dropped)
    values <- rbind(values, T_minus_F = values["T", ] - values["F", ],
                    T_minus_M = values["T", ] - values["M", ])
    bounds <- apply(values, 1, genomic_interval)
    omissions[[label]] <- values
    estimates[[label]] <- data.table(source = label, evaluation = evaluation[k], n = nrow(genes),
        metric = colnames(bounds), estimate = bounds[1, ], genome_lower = bounds[2, ], genome_upper = bounds[3, ])
}
summary <- rbindlist(estimates)
print(summary[metric %in% c("T", "F", "T_minus_F")])
saveRDS(list(genes = genes, observations = observed, ca = ca, design = design,
             predictions = predictions, evaluation = evaluation, columns = test_columns, omitted = omissions),
        file.path(out, "ca_inputs.rds"))
write_precise(summary, file.path(out, "ca.tsv"))
cat("Saved recomputed CA and CG contrasts at both levels of donor overlap in", out, "\n")
