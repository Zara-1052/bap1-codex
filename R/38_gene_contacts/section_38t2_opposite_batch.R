# 38_gene_contacts/section_38t2_opposite_batch.R
# What predicts the other DNA batch inside genes and across gene means?
# Unit  one 5 kb position or one gene, withheld with its whole chromosome
# Inputs  38f1 positions, RNA counts and external tracks, 34b effective sizes,
#         38p2 model definitions
# Outputs  tables/synthesis/transfer_{training,scores,changes,terms}.tsv,
#          transfer_{within,between}.rds
# Working directory  research/R
# Rscript 38_gene_contacts/section_38t2_opposite_batch.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/ridge_transfer.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
folder <- file.path(input, "synthesis")
dir.create(folder, showWarnings = FALSE)
x <- as.data.table(readRDS(file.path(input, "scale_input.rds")))
rna <- readRDS(file.path(input, "rna_5kb.rds"))
lab <- readRDS(file.path(input, "states.rds"))
reference <- readRDS(file.path(input, "external.rds"))
libraries <- fread("34_regional/tables/rna_bin_libraries.tsv")
definitions <- fread(file.path(input, "scale_terms.tsv"))
tests <- c("P12","lab_RNA","lab_ac","external_ac","granule","external","normal","normal_plus_A","full")
outcomes <- c("T1","T2","F1","F2")
reverse_batch <- c("T2","T1","F2","F1")
keys <- c("chrom","start","gene")
penalty <- .02

# 38t2.1  Rebuild the covariates from their measured rows ------------------
# Keep both boundaries implicit in the regular 5 kb grid. Account for
# every position and verify its gene before applying any scaling.
take_positions <- function(d) {
    stopifnot(!anyDuplicated(d, by = keys))
    i <- d[x, on = keys, which = TRUE]
    if (anyNA(i)) { print(x[which(is.na(i))[1]]); stop("Unmatched position") }
    stopifnot(!anyDuplicated(i))
    d[i]
}
external <- c("ac10","ac14","ac20","P7_gc","P14_gc","adult_gc","P7_other","P14_other","adult_other")
marks <- c("c_adult_ub","d_adult_ub","c_adult_ac","d_adult_ac","c_adult_atac","d_adult_atac")
ref <- take_positions(reference)
local <- take_positions(lab)
counts <- take_positions(rna)
stopifnot(!anyDuplicated(x, by = keys), all(x$start %% 5000L == 0L),
          identical(libraries$sample, setdiff(names(counts),keys)))
measured <- cbind(ref[, ..external],local[, ..marks])
raw <- as.matrix(counts[, libraries$sample, with = FALSE])
cpm <- sweep(raw * 1e6, 2, libraries$effective, "/")
measured[, RNA := log2(.1 + rowMeans(cpm[, 1:7]))]
measured[, RNA_diff := log2(.1 + rowMeans(cpm[, 8:14])) - RNA]
for (field in names(measured)) {
    stopifnot(max(abs(x[[field]] - measured[[field]])) < 1e-10)
    set(x, j = field, value = measured[[field]])
}
print(head(cbind(x[, ..keys],measured[, .(ac20,c_adult_ac,RNA,RNA_diff)])))

# 38t2.2  Distinguish gene means from deviations at each position ---------
# A squared predictor is averaged over positions after squaring.
# A gene-level term has no within-gene variation and drops out there.
variables <- setNames(strsplit(definitions$features[match(tests, definitions$set)], ",", fixed = TRUE), tests)
features <- sort(unique(unlist(variables)), method = "radix")
for (term in features[endsWith(features, "_sq")]) {
    set(x, j = term, value = x[[sub("_sq$", "", term)]]^2)
}
columns <- c(features, outcomes)
values <- as.matrix(x[, ..columns])
gene <- match(x$gene, sort(unique(x$gene)))
sizes <- tabulate(gene)
means <- rowsum(values, gene) / sizes
deviations <- values - means[gene, ]
first <- match(seq_along(sizes), gene)
stopifnot(all(x$cc == x$cc[first][gene]), all(sizes[gene] == x$bin_count), min(sizes) >= 6L,
          max(abs(rowsum(deviations, gene))) < 1e-8)
print(head(means[, c("adult_gc","ac20","T1","T2","F1","F2")]))

# 38t2.3  Use complete training matrices for each chromosome ----------------
# Control-only P12 DNA and geometry give the first predictor set.
# To score estimates of T1, fit to T2 on the other chromosomes.
# 38p2 subtracts held-out sums. Here the training data themselves are
# centered and rescaled in each fold before a Cholesky ridge solve.
example <- standardized_ridge(means[, variables$P12], means[, reverse_batch],
    train = x$cc[first] != 1L, weights = rep(1, nrow(means)), penalty = penalty)
print(head(cbind(means[x$cc[first] == 1L,"T1"], example$prediction[,1])))
cat("First training weight times penalty", example$alpha, "\n")

fit_level <- function(data, chr, weights, level, units) {
    stopifnot(setequal(chr,1:19), all(is.finite(data)), abs(sum(weights)-length(sizes)) < 1e-8)
    observed <- data[, outcomes]
    fit_to <- data[, reverse_batch]
    # The held-out error is scaled by the variation in the target batch.
    center <- colSums(observed * weights) / sum(weights)
    denominator <- colSums(sweep(observed, 2L, center)^2 * weights)
    predictions <- copy(units)
    terms <- fits <- scores <- list()
    for (test in tests) {
        all_inputs <- data[, variables[[test]], drop = FALSE]
        centered <- sweep(all_inputs, 2, colMeans(all_inputs))
        keep <- sqrt(colMeans(centered^2)) > 1e-8
        terms[[test]] <- data.table(level, test, term = colnames(all_inputs), kept = keep)
        predictors <- all_inputs[, keep, drop = FALSE]
        held_out <- matrix(NA_real_, nrow(observed), length(outcomes), dimnames = dimnames(observed))
        for (k in 1:19) {
            train <- chr != k
            model <- standardized_ridge(predictors, fit_to, train, weights, penalty)
            held_out[!train, ] <- model$prediction
            # Each column carries the name of the batch being evaluated.
            beta <- as.data.table(model$coefficients)
            setnames(beta, outcomes)
            fits[[paste(test,k)]] <- cbind(data.table(level, test, chrom = k,
                term = colnames(predictors), center = model$center, scale = model$scale,
                alpha = model$alpha, n_training = sum(train)), beta)
        }
        stopifnot(all(is.finite(held_out)))
        score <- 1 - colSums((held_out - observed)^2 * weights) / denominator
        scores[[test]] <- data.table(level, test, outcome = outcomes, training = reverse_batch,
                                     score = score, units = nrow(observed))
        for (key in outcomes) set(predictions, j = paste(test,key,sep="_"), value = held_out[,key])
        cat(level, test, ncol(predictors), "predictors,", nrow(observed), "held-out rows\n")
    }
    list(terms = rbindlist(terms), training = rbindlist(fits),
         scores = rbindlist(scores), predictions = predictions)
}
between <- fit_level(means, x$cc[first], rep(1, length(sizes)), "between", x[first, .(gene)])
within <- fit_level(deviations, x$cc, 1 / sizes[gene], "within", x[, ..keys])

# 38t2.4  What does change in H2AK119ub add after activity change? ----------
# The prior model already contains the control mark, control RNA, and
# local changes in ATAC, H3K27ac and RNA, including their squared terms.
scores <- rbind(between$scores, within$scores)
gain <- scores[, .(score = score[test == "full"] - score[test == "normal_plus_A"]),
               by = .(level, outcome)]
gain[, test := "U_last"]
print(gain)
write_precise(rbind(between$terms, within$terms), file.path(folder,"transfer_terms.tsv"))
write_precise(rbind(between$training, within$training), file.path(folder,"transfer_training.tsv"))
write_precise(scores, file.path(folder,"transfer_scores.tsv"))
write_precise(gain, file.path(folder,"transfer_changes.tsv"))
saveRDS(between$predictions, file.path(folder,"transfer_between.rds"))
saveRDS(within$predictions, file.path(folder,"transfer_within.rds"))
cat("Saved full-matrix scores and predictions in", folder, "\n")
