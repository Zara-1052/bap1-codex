# 36_architecture/section_36c1_normal_profiles.R
# Which megabases support comparison across Hi-C and a normal granule atlas?
# Unit  one megabase with eligible sub-bins, then one normal cohort
# Inputs  36a1 and 36b1–2, 33a clean PC1 bins, 33g3 trans A/B profiles
# Outputs  36_architecture/tables/{reference.rds,reference.tsv.gz,
#          cohorts.tsv,cell_groups.rds,cell_groups.tsv.gz,sub_bins.rds}
# Working directory  research/R. Rscript 36_architecture/section_36c1_normal_profiles.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/megabases.R")
source("32_promoters/region_marks.R")
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
cells <- readRDS(file.path(out, "cells.rds"))
colors <- readRDS(file.path(out, "published.rds"))
libraries <- fread(file.path(out, "libraries.tsv"))$id
pc1 <- readRDS("33_compartments/tables/pc1_bins.rds")
trans <- readRDS("33_compartments/tables/trans/replicates.rds")
stopifnot(identical(rownames(colors), cells$id), !anyDuplicated(trans, by = c("chrom","b100")))

# 36c1.1  A common region can still have different local coverage ----------
# Average the eligible 25 kb PC1 bins and the eligible 100 kb trans log
# ratios separately. Keep the counts for both measurements.
pc <- pc1[clean == TRUE, c("chrom","start",libraries), with = FALSE]
pc[, idx := megabase_index(chrom, start, grid)]
ab_fields <- paste0(libraries, "_balanced_AoverB")
ab <- trans[, c("chrom","b100",ab_fields), with = FALSE]
ab[, idx := megabase_index(chrom, b100 * 100000L, grid)]
# Tiny differences in the last bit can split tied PC1 changes when
# testing the wider supports in 36d3. Use compensated group sums in
# source order within each megabase, as in the original grouped means.
means_by_mb <- function(table, fields, count_name) {
    keys <- sort(unique(table$idx))
    index <- match(table$idx, keys)
    order <- order(index, method = "radix")
    n <- tabulate(index, length(keys))
    totals <- group_totals(index[order], as.matrix(table[order, ..fields]), length(keys))
    answer <- data.table(idx = keys)
    set(answer, j = count_name, value = n)
    cbind(answer, as.data.table(totals / n))
}
pc_mean <- means_by_mb(pc, libraries, "n25")
ab_mean <- means_by_mb(ab, ab_fields, "n100")
setnames(pc_mean, libraries, paste0("pc_", libraries))
setnames(ab_mean, ab_fields, paste0("transAB_", libraries))
reference <- pc_mean[grid, on = "idx"]
reference <- ab_mean[reference, on = "idx"]
stopifnot(all(reference$idx == grid$idx))
reference[, ncpg_proxy := cpg * 1e6]
reference[, support := colMeans(is.finite(colors))]
reference[, valid := aut & !is.na(n25) & n25 >= 32 & !is.na(n100) & n100 >= 8 &
                        support >= .9 & is.finite(cpg)]
print(reference[, .(eligible = sum(valid), all = .N), by = chrom])
stopifnot(sum(reference$valid) > 1500L)
saveRDS(list(pc = pc[, .(chrom, start, idx)], trans = ab[, .(chrom, b100, idx)]),
        file.path(out, "sub_bins.rds"))

# 36c1.2  Compare chronological and structural groupings -----------------
# One cell may occur in several reference groups. Each group contributes
# one profile per region. Within each group, weight observed cells equally.
members <- function(labels, include) {
    rows <- which(include)
    split(rows, factor(labels[rows], levels = sort(unique(labels[rows]), method = "radix")))
}
groups <- members(cells$pool, rep(TRUE, nrow(cells)))
granule <- cells$gc
age_labels <- paste0(cells$cohort, cells$age)
stage14 <- granule & cells$cohort == "B" & cells$age == 14
extra <- c(members(cells$type, granule), members(age_labels, granule),
           members(paste0("B14", cells$type), stage14))
for (label in names(extra)) groups[[label]] <- extra[[label]]
groups$D <- which(granule & cells$cohort == "D")
groups$old <- which(granule & cells$cohort == "B" & cells$age >= 365)
group_rows <- rbindlist(lapply(names(groups), function(label) {
    rows <- groups[[label]]
    data.table(label, id = cells$id[rows], n = length(rows), eligible = length(rows) >= 5L)
}))
print(group_rows[label %in% c("B14","B56","F14","F56"), .N, by = label])
saveRDS(groups, file.path(out, "cell_groups.rds"))
write_precise(group_rows, file.path(out, "cell_groups.tsv.gz"))

# 36c1.3  Normal scores with and without standardizing each cell ----------
# The deposited fraction times 10^6 gives equivalent CGs per million
# valid dinucleotides. Centering and scaling within a nucleus instead asks
# about relative composition. Each missing measurement stays out of its mean.
scores <- colors[, reference$valid] * 1e6
scaled <- t(standardize_mb(t(scores), na.rm = TRUE))
cohorts <- list()
for (label in names(groups)) {
    i <- groups[[label]]
    if (length(i) < 5L) next
    counts <- cells[i]
    cohorts[[label]] <- data.table(label, cells = length(i), mean_ultra = mean(counts$ultra),
            sd_ultra = sd(counts$ultra), median_contacts = median(counts$pairs))
    reference[valid == TRUE, (paste0("raw_", label)) := colMeans(scores[i, , drop = FALSE], na.rm = TRUE)]
    reference[valid == TRUE, (paste0("z_", label)) := colMeans(scaled[i, , drop = FALSE], na.rm = TRUE)]
}
cohort_counts <- rbindlist(cohorts)
fields <- paste0("raw_", c("B14","B56","F14","F56","S1","S5"))
stopifnot(all(is.finite(as.matrix(reference[valid == TRUE, ..fields]))))
first <- reference[valid == TRUE, idx[1L]]
print(reference[idx == first, .(idx, chrom, center, n25, n100, support, raw_B14, raw_B56)])
print(head(cells[groups$B14, .(id, partner_cpg = colors[groups$B14, first + 1L] * 1e6)]))
saveRDS(reference, file.path(out, "reference.rds"))
write_precise(reference, file.path(out, "reference.tsv.gz"))
write_precise(cohort_counts, file.path(out, "cohorts.tsv"))
cat("Saved", sum(reference$valid), "eligible regions and", nrow(cohort_counts), "profiles in", out, "\n")
