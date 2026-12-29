# 38_gene_contacts/section_38h2_directions.R
# How often do H, its share and total CG change in the same gene?
# Unit  one gene per comparison, with adult batches retained separately
# Input  38h1 gene-level changes under two reference rankings
# Outputs  tables/scale_counts.tsv, direction_membership.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38h2_directions.R

source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")
out <- gene_table_dir
genes <- readRDS(file.path(out, "scale_genes.rds"))[mass == "equal"]
suffix <- list(adult = "", both_batches = c("_b1", "_b2"), P12 = "_P12")

# 38h.6  What counts as recurrence? -----------------------------------------
# A positive change means an increase in the high-minus-low difference.
# The nominated pattern combines more H, less F and more T at higher normal
# activity in relative terms. These three measures share underlying counts.
main <- genes[local == "ac20"]
print(main[, .(genes = .N, positive_H = sum(H > 0),
    both_H = sum(H_b1 > 0 & H_b2 > 0), combined = sum(H > 0 & F < 0 & T > 0)),
    by = .(top = ac20_q == 5L)])

# 38h.7  Hold the fifth labels fixed for chromosome omissions ----------------
# Report risk differences in percentage points. Estimate intervals for
# ratios on the log scale only when both numerators stay positive.
count_without <- function(selected, chromosome) {
    by_chromosome <- tabulate(chromosome[selected], nbins = 19L)
    c(sum(selected), sum(selected) - by_chromosome)
}
event_frequency <- function(event, top, chromosome) {
    n_high <- count_without(top, chromosome)
    n_other <- count_without(!top, chromosome)
    a <- count_without(event & top, chromosome)
    b <- count_without(event & !top, chromosome)
    first <- a / n_high
    rest <- b / n_other
    difference <- genomic_interval(100 * (first - rest))
    ratio <- if (all(a > 0) && all(b > 0)) exp(genomic_interval(log(first / rest))) else rep(NA_real_, 3)
    data.table(top = a[1], n_top = n_high[1], rest = b[1], n_rest = n_other[1],
        top_p = first[1], rest_p = rest[1], delta = difference[1], d_lo = difference[2], d_hi = difference[3],
        ratio = ratio[1], ratio_lo = ratio[2], ratio_hi = ratio[3])
}
summary <- decisions <- list()
for (key in two_scores) {
    group <- genes[local == key]
    top <- group[[paste0(key, "_q")]] == 5L
    for (timing in names(suffix)) for (direction in c("expected", "reverse")) {
        sign <- if (direction == "expected") 1 else -1
        values <- function(mark) as.matrix(group[, paste0(mark, suffix[[timing]]), with = FALSE])
        h <- sign * values("H") > 0
        f <- sign * values("F") < 0
        t <- sign * values("T") > 0
        events <- list(H = h, F = f, T = t, H_and_F = h & f, H_and_T = h & t, all_three = h & f & t)
        members <- data.table(gene = group$gene, cc = group$cc, reference = key, top,
                              timing = timing, pattern = direction)
        for (feature in names(events)) {
            x <- events[[feature]]
            event <- rowSums(x) == ncol(x)
            set(members, j = feature, value = event)
            labels <- data.table(reference = key, timing = timing, pattern = direction, features = feature)
            summary[[paste(key, timing, direction, feature)]] <- cbind(labels, event_frequency(event, top, group$cc))
        }
        decisions[[paste(key, timing, direction)]] <- members
    }
}
table <- rbindlist(summary)
print(table[reference == "ac20" & features %in% c("H", "all_three")])
write_precise(table, file.path(out, "scale_counts.tsv"))
fwrite(rbindlist(decisions), file.path(out, "direction_membership.tsv.gz"), sep = "\t")
cat("Saved individual signs, proportions and genomic intervals in", out, "\n")
