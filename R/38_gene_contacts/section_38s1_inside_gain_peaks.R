# 38_gene_contacts/section_38s1_inside_gain_peaks.R
# How can 5hmCG rise inside H2AK119ub gains when its share of modified CG falls?
# Unit  two disjoint regions of the same eligible gene, measured in 16 pools
# Inputs  38l1 direct per-gene DNA means for full peaks and the rest of the gene
# Outputs  38_gene_contacts/tables/synthesis/arm_*.tsv and arm_changes.rds
# Working directory  research/R
# Rscript 38_gene_contacts/section_38s1_inside_gain_peaks.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
folder <- file.path(input, "synthesis")
dir.create(folder, showWarnings = FALSE, recursive = TRUE)
direct <- readRDS(file.path(input, "direct_regions.rds"))
labels <- fread(file.path(input, "libraries.tsv"))[order(offset)]
stopifnot(identical(labels$offset, 0:15))
pools <- c("F1","F2","M1","M2")
control <- 1:4
mutant <- 5:8

# 38s1.1  Restrict the share only if its denominator can be formed ----------
# The main comparison admits at least ten CpGs on each side. A zero
# classified sum in even one adult pool makes the paired shares unavailable.
arm <- function(side, selection = "all") {
    x <- direct[arm == side & test == selection][order(gene)]
    stopifnot(!anyDuplicated(x$gene), min(x$sites) >= 10L)
    x
}
inside <- arm("inside")
rest <- arm("rest")
stopifnot(identical(inside$gene_id, rest$gene_id), identical(inside$gene, rest$gene))
values <- function(d, mark) as.matrix(d[, paste0(mark, 0:7), with = FALSE])
positive_sum <- function(d) rowSums(values(d, "M") + values(d, "H") <= 0) == 0
membership <- inside[, .(gene, gene_id, chrom, inside_sites = sites)]
membership[, rest_sites := rest$sites]
membership[, inside_defined := positive_sum(inside)]
membership[, rest_defined := positive_sum(rest)]
membership[, eligible := inside_defined & rest_defined]
defined <- membership$eligible
print(membership[, .N, by = .(inside_defined, rest_defined)])
print(membership[eligible == FALSE][1])
write_precise(membership, file.path(folder, "arm_genes.tsv"))

# 38s1.2  Subtract matched adult pools, then average over genes -------------
# At P12 we reproduce the published pairing by sex and replicate number.
# The labels within sex do not define matched animals. Section 38s1.4
# shows the effect of using sex in a model without pairing by suffix.
change <- function(levels) {
    effect <- levels[, mutant] - levels[, control]
    colnames(effect) <- pools
    effect
}
adult_peak <- change(values(inside, "H"))
adult_rest <- change(values(rest, "H"))
early_peak <- change(values(inside, "PH"))
early_rest <- change(values(rest, "PH"))
adult_gap <- adult_peak - adult_rest
early_gap <- early_peak - early_rest
print(head(cbind(membership[, .(gene_id)], as.data.table(adult_gap))))
batch_means <- function(x) cbind(first = (x[,1] + x[,3]) / 2, second = (x[,2] + x[,4]) / 2)
a <- batch_means(adult_peak)
b <- batch_means(adult_rest)
recurrence <- cbind(membership[, .(gene, gene_id)], data.table(
    inside1 = a[,1], inside2 = a[,2], rest1 = b[,1], rest2 = b[,2],
    rises_only_inside = rowSums(a > 0 & b < 0) == 2L,
    falls_only_inside = rowSums(a < 0 & b > 0) == 2L))
print(recurrence[, .(rise = sum(rises_only_inside), fall = sum(falls_only_inside))])
write_precise(recurrence, file.path(folder, "arm_recurrence.tsv"))

# 38s1.3  Compute contributions on each gene and pool before averaging -----
# H is S times f. S is M + H in points, excluding untyped modifications.
# Multiply the S difference by the midpoint share, and the f difference
# by the midpoint S. This identity applies before any averaging or rounding.
parts <- function(d) {
    H <- values(d, "H")
    M <- values(d, "M")
    T <- values(d, "T")
    S <- H + M
    stopifnot(all(S > 0))
    f <- H / S
    amount <- change(S) * (f[, control] + f[, mutant]) / 2
    share <- change(f) * (S[, control] + S[, mutant]) / 2
    stopifnot(max(abs(change(H) - amount - share)) < 1e-10)
    list(H = change(H), T = change(T), M = change(M), F = 100 * change(f),
         H_amount = amount, H_composition = share)
}
components <- list(inside = parts(inside[defined]), rest = parts(rest[defined]))
ages <- list(inside = list(age_P12 = early_peak, age_adult = adult_peak),
             rest = list(age_P12 = early_rest, age_adult = adult_rest))
# Omission zero is the full estimate. The other entries omit every
# measured gene on chr1 through chr19, keeping the pools fixed.
summarize_arms <- function(arm, label, changes, chrom) {
    per_gene <- rowMeans(changes)
    per_pool <- colMeans(changes)
    omit <- vapply(0:19, function(j) mean(per_gene[chrom != paste0("chr", j)]), 0.0)
    interval <- genomic_interval(omit)
    half <- qt(.975, 3) * sd(per_pool) / 2
    cbind(data.table(arm, label, n = length(per_gene),
        estimate = interval[1], lo = interval[2], hi = interval[3],
        pool_lo = mean(per_pool) - half, pool_hi = mean(per_pool) + half),
        as.data.table(as.list(per_pool)), as.data.table(as.list(setNames(omit, paste0("omit", 0:19)))))
}
summary <- list()
for (region in names(ages)) {
    for (label in names(ages[[region]])) {
        summary[[paste(region, label)]] <- summarize_arms(region, label, ages[[region]][[label]], inside$chrom)
    }
    for (label in names(components[[region]])) {
        summary[[paste(region, label)]] <- summarize_arms(region, label, components[[region]][[label]],
                                                         inside$chrom[defined])
    }
}
estimates <- rbindlist(summary)
stopifnot(nrow(estimates) == 16L, !anyDuplicated(estimates, by = c("arm", "label")))
print(estimates[, .(arm, label, n, estimate, lo, hi)])
saveRDS(list(ages = ages, components = components), file.path(folder, "arm_changes.rds"))
write_precise(estimates, file.path(folder, "arm_estimates.tsv"))

# 38s1.4  Do choices of P12 pairing change the uncertainty? ----------------
# Each sex has two early control pools and two early mutant pools.
# There are four ways to align the two sets of suffixes. In the final
# row all eight early pool values enter the model individually.
adult <- colMeans(adult_gap)
p12 <- colMeans(values(inside, "PH") - values(rest, "PH"))
p12_pairings <- list(original = 5:8, reverse_female = c(6,5,7,8),
                     reverse_male = c(5,6,8,7), reverse_both = c(6,5,8,7))
age_interval <- function(method, young, variance, df) {
    late <- mean(adult)
    v <- var(adult) / length(adult)
    nu <- (variance + v)^2 / (variance^2 / df + v^2 / 3)
    half <- qt(.975, nu) * sqrt(variance + v)
    data.table(method, P12 = young, adult = late, P12_se = sqrt(variance), P12_df = df,
        estimate = late - young, lo = late - young - half, hi = late - young + half, pool_df = nu)
}
age_checks <- lapply(names(p12_pairings), function(method) {
    differences <- p12[p12_pairings[[method]]] - p12[control]
    age_interval(method, mean(differences), var(differences) / 4, 3)
})
young <- labels[stage == "P12", .(sample_id, sex, condition)]
young[, gap := p12]
model <- lm(gap ~ sex + condition, data = young)
coefficient <- "conditionmutant"
sex_adjusted <- age_interval("sex_adjusted", coef(model)[[coefficient]],
    vcov(model)[coefficient, coefficient], df.residual(model))
intervals <- rbindlist(c(age_checks, list(sex_adjusted)))
stopifnot(diff(range(intervals$estimate)) < 1e-10)
print(intervals)
write_precise(intervals, file.path(folder, "arm_age_intervals.tsv"))

# 38s1.5  Is the adult gap still visible within accessible sites? ----------
# Hold the set of genes fixed while moving the CpG boundary. The first
# column uses all sites of these genes, the second only ATAC-positive sites.
open_inside <- arm("inside", "ATAC")
open_rest <- arm("rest", "ATAC")
index <- match(open_inside$gene, inside$gene)
stopifnot(!anyNA(index), identical(open_inside$gene, open_rest$gene))
accessible <- change(values(open_inside, "H")) - change(values(open_rest, "H"))
sensitivity <- rbind(summarize_arms("difference", "same_genes", adult_gap[index, ], inside$chrom[index]),
                     summarize_arms("difference", "ATAC", accessible, open_inside$chrom))
print(sensitivity[, .(label, n, estimate, lo, hi)])
write_precise(sensitivity, file.path(folder, "arm_accessible.tsv"))
cat("Saved the paired effects and 19 omissions per contrast in", folder, "\n")
