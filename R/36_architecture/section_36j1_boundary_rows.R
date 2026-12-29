# 36_architecture/section_36j1_boundary_rows.R
# Do the counts, probabilities and printed χ² refer to the same boundary?
# Unit  one 25 kb mouse locus and 15 structural cell types in Tan Table S6
# Inputs  original NIHMS1985639 Table S6 mouse sheet and four Figure S23B coordinates
# Outputs  36_architecture/tables/{s6.rds,boundary_audit.tsv.gz,boundary_diagnostic.tsv,
#          boundary_mapping.tsv.gz,recovered_boundaries.tsv.gz,s23b_examples.tsv,
#          boundary_continuity.tsv,boundary_order.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36j1_boundary_rows.R

suppressPackageStartupMessages({ library(data.table); library(readxl) })
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
path <- file.path(root, "NIHMS1985639-supplement-Table_S6.xlsx")
s6 <- as.data.table(read_xlsx(path, sheet = "mouse"))
cutoff <- 1e-9
groups <- sub(" with boundary$", "", names(s6)[7:21])
stopifnot(identical(names(s6)[22:36], paste(groups, "total")),
          identical(names(s6)[37:51], paste(groups, "boundary probability")))
counts <- as.matrix(s6[, 7:21])
total <- as.matrix(s6[, 22:36])
probability <- as.matrix(s6[, 37:51])
target <- s6[["chi-squared"]]
stopifnot(ncol(s6) == 51L, all(s6$chromosome %in% paste0("chr", 1:19)),
          all(s6$FDR < .001), all(s6[["start (bp)"]] %% 25000 == 0),
          all(s6[["center (bp)"]] == s6[["start (bp)"]] + 12500),
          all(s6[["end (bp)"]] == s6[["start (bp)"]] + 25000))

# 36j1.1  Recalculate the uncorrected Pearson test on each 2 × 15 table ---
# Success denotes the presence of a boundary. Expected counts depend on
# the row-specific pooled fraction and each cell type's total. The two
# contributions simplify to the denominator n p (1 − p).
stopifnot(all(counts >= 0 & counts <= total), max(abs(counts / total - probability)) < 1e-12)
fraction <- rowSums(counts) / rowSums(total)
stopifnot(all(fraction > 0 & fraction < 1))
expected <- total * fraction
recomputed <- rowSums((counts - expected)^2 / (expected * (1 - fraction)))
p_raw <- pchisq(recomputed, 14L, lower.tail = FALSE)
audit <- cbind(s6[, 1:6], recomputed, p_raw)
print(head(audit, 10L))
write_precise(audit, file.path(out, "boundary_audit.tsv.gz"))

# 36j1.2  Compare printed order with sorted values and adjacency -----------
# Do the same statistics appear as an unordered set? This is only a
# diagnostic of row alignment. Sorting cannot identify a locus by itself.
adjacent <- function(i) {
    a <- probability[head(i,-1), ]
    b <- probability[tail(i,-1), ]
    cor(c(a), c(b))
}
coordinate <- order(s6$chromosome, s6[["start (bp)"]], method = "radix")
near <- function(x, y) abs(x-y) <= 1e-8 + 1e-8 * abs(y)
diagnostic <- data.table(n = length(target), descending = all(diff(target) <= 0),
        matching = sum(near(recomputed, target)), rho = cor(target, recomputed, method = "spearman"),
        same_sorted = sum(near(sort(recomputed), sort(target))), p_over = sum(p_raw > .001),
        raw_neighbor = adjacent(seq_along(target)), genomic_neighbor = adjacent(coordinate))
print(diagnostic)
print(quantile(sort(recomputed) / sort(target), c(0,.1,.5,.9,1)))
write_precise(diagnostic, file.path(out, "boundary_diagnostic.tsv"))

# 36j1.3  Infer candidate count rows without using a Hi-C outcome ----------
# Independently compute both cells of each success/failure column.
# Check every 50th row using the standard contingency-table implementation.
yes <- rowSums(counts) * total / rowSums(total)
no <- rowSums(total - counts) * total / rowSums(total)
pearson <- rowSums((counts - yes)^2 / yes) + rowSums((total - counts - no)^2 / no)
for (i in seq.int(1L, nrow(s6), by = 50L)) {
    contingency <- rbind(counts[i, ], total[i, ] - counts[i, ])
    direct <- suppressWarnings(chisq.test(contingency, correct = FALSE))$statistic
    stopifnot(abs(direct - pearson[i]) <= cutoff)
}
sorted <- order(pearson, method = "radix")
inferred <- integer(nrow(s6))
inferred[order(target, method = "radix")] <- sorted
gap <- abs(pearson[inferred] - target)
stopifnot(max(gap) <= cutoff)
candidates <- findInterval(target + cutoff, pearson[sorted]) -
              findInterval(target - cutoff, pearson[sorted], left.open = TRUE)
mapping <- cbind(s6[, 1:6], count_row_excel = inferred + 1L,
                 locus_row_excel = seq_len(nrow(s6)) + 1L, candidates = candidates)
print(mapping[, .N, by = candidates])
cat("Maximum absolute discrepancy after ordering", max(gap), "\n")
write_precise(cbind(mapping, gap), file.path(out, "boundary_mapping.tsv.gz"))

# Keep only the uniquely recoverable assignments. The original counts
# remain in the separate deposited sheet. Do not impose an ordering on ties.
columns <- c(S1 = 1L, S2 = 2L, S3 = 3L, S4 = 4L, S5 = 5L, FNS1 = 9L, PCS1 = 6L, FNS2 = 10L, PCS2 = 7L)
values <- probability[inferred, columns]
colnames(values) <- names(columns)
reassigned <- cbind(mapping, as.data.table(values))[candidates == 1L]
ordered <- reassigned[order(count_row_excel)]
cat("In inferred count order", 1L + sum(head(ordered$chromosome,-1) != tail(ordered$chromosome,-1)),
    "chromosome runs and", sum(diff(ordered[["start (bp)"]]) > 0), "increasing positions\n")
coverage <- ordered[, .(first = min(count_row_excel), last = max(count_row_excel), n = .N), by = chromosome]
write_precise(coverage, file.path(out, "boundary_order.tsv"))
write_precise(reassigned, file.path(out, "recovered_boundaries.tsv.gz"))
saveRDS(list(printed = s6, recovered = reassigned, groups = groups, inferred = inferred,
             candidates = candidates, pearson = pearson), file.path(out, "s6.rds"))

# 36j1.4  Check the inference on neighbors and four pictured intervals ----
# Match Figure S23B's 8 Mb axes. Do the largest printed statistics occur
# near the four pictured centers? This supports retaining the coordinate
# side of the join. The authors have not confirmed the reassignment.
illustrations <- data.table(chromosome = c("chr5","chr16","chr4","chr15"),
                  center = c(131987500,34287500,104512500,103287500))
examples <- rbindlist(lapply(seq_len(nrow(illustrations)), function(i) {
    ch <- illustrations$chromosome[i]
    bp <- illustrations$center[i]
    local <- reassigned[chromosome == ch & abs(`center (bp)` - bp) <= 4000000]
    peak <- local[which.max(`chi-squared`)]
    cbind(pictured = bp, offset = peak[["center (bp)"]] - bp, peak)
}))
print(examples[, .(chromosome, pictured, offset, count_row_excel, S4, PCS2)])
write_precise(examples, file.path(out, "s23b_examples.tsv"))
compare <- copy(reassigned)
for (k in 1:5) set(compare, j = paste0("old_S",k), value = probability[compare$locus_row_excel - 1L, k])
setorder(compare, chromosome, `start (bp)`)
first <- which(head(compare$chromosome,-1L) == tail(compare$chromosome,-1L) & diff(compare[["start (bp)"]]) == 25000)
continuity <- list()
for (score in c(paste0("S",1:5),"delta")) for (prefix in c("","old_")) {
    v <- if (score == "delta") compare[[paste0(prefix,"S4")]] - compare[[paste0(prefix,"S2")]] else compare[[paste0(prefix,score)]]
    continuity[[length(continuity)+1L]] <- data.table(score, assignment = if (nzchar(prefix)) prefix else "recovered",
                 neighbors = length(first), r = cor(v[first], v[first + 1L]))
}
summary <- rbindlist(continuity)
print(summary[score == "delta"])
write_precise(summary, file.path(out, "boundary_continuity.tsv"))
cat("Saved the original sheet and", nrow(reassigned), "uniquely inferred boundary rows in", out, "\n")
