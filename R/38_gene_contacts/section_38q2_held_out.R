# 38_gene_contacts/section_38q2_held_out.R
# After baseline matching, is a smaller difference due to different genes?
# Unit  one gene with all its eligible pairs or one selected contrast
# Inputs  38q1 position IDs and 38f DNA and local predictor levels
# Outputs  tables/local_checks.tsv and local_gene_contrasts.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38q2_held_out.R

source("38_gene_contacts/scale_fifths.R")
source("38_gene_contacts/peak_arms.R")
source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
material <- scale_materials()
s <- material$bins
dna <- material$dna
pairs <- readRDS(file.path(out, "selection_pairs.rds"))[scope == "all"]
features <- c("T", "H", "M", "F", "control_T", "control_H", "P_T", "P_H", "ac20", "ac10", "d_adult_ub", "d_adult_ac")
stopifnot(all(s$gene[pairs$i + 1L] == pairs$gene), all(s$start[pairs$i + 1L] == pairs$hi_start),
          all(s$gene[pairs$j + 1L] == pairs$gene), all(s$start[pairs$j + 1L] == pairs$lo_start))

# 38q.5  Calculate paired differences first, then the gene mean -------------
# Each paired high/low difference uses the specified held-away libraries.
# For the unrestricted comparison include all four sex/batch positions.
gene_gaps <- function(positions, test) {
    info <- copy(s[, .(P_T, P_H, ac20, ac10, d_adult_ub, d_adult_ac)])
    for (mark in c("T", "H", "F", "M")) {
        x <- dna[[mark]]
        ctrl <- pool_mean(x[, 8L + test, drop = FALSE])
        mut <- pool_mean(x[, 12L + test, drop = FALSE])
        set(info, j = mark, value = mut - ctrl)
        if (mark %in% c("T", "H")) set(info, j = paste0("control_", mark), value = ctrl)
    }
    order <- order(positions$gene, seq_len(nrow(positions)))
    sorted <- positions[order]
    g <- sorted$gene
    n <- tabulate(match(g, unique(g)))
    scores <- as.matrix(info[, ..features])
    gap <- scores[sorted$i + 1L, ] - scores[sorted$j + 1L, ]
    mean <- combine_strata(gap, g) / n
    cbind(data.table(gene = unique(g), cc = s$cc[match(unique(g), s$gene)]), as.data.table(mean))
}
subtract_genes <- function(full, alternative) {
    ids <- intersect(full$gene, alternative$gene)
    a <- full[match(ids, gene)]
    b <- alternative[match(ids, gene)]
    stopifnot(identical(a$cc, b$cc))
    delta <- as.matrix(a[, ..features]) - as.matrix(b[, ..features])
    cbind(a[, .(gene, cc)], as.data.table(delta))
}
summary_by_gene <- function(x, screen, group) {
    stopifnot(!anyDuplicated(x$gene), setequal(x$cc, 1:19))
    rbindlist(lapply(features, function(feature) {
        d <- x[[feature]]
        ci <- genomic_interval(mean_by_omission(d, x$cc))
        data.table(screen = screen, group = group, genes = length(d), feature = feature,
            estimate = ci[1], lo = ci[2], hi = ci[3], positive = sum(d > 0), negative = sum(d < 0))
    }))
}

# 38q.6  Hold gene membership fixed when changing activity definitions -------
unrestricted <- pairs[match == "unrestricted"]
primary <- unrestricted[selection == "ac20"]
full <- gene_gaps(primary, 1:4)
effects <- list(all = summary_by_gene(full, "all", "ac20"))
records <- list(all = full)
for (reference in c("ac10", "ac14", "RNA", "c_adult_ac")) {
    alternate <- gene_gaps(unrestricted[selection == reference], 1:4)
    delta <- subtract_genes(full, alternate)
    group <- paste0("ac20_minus_", reference)
    effects[[group]] <- summary_by_gene(delta, "all", group)
    records[[group]] <- delta
}

# 38q.7  Separate the gene restriction from the choice of positions --------
# The screen field identifies the *other* adult batch, held out of the
# response. Matching and unrestricted gaps therefore use identical columns.
for (method in c("close", "tight")) for (batch in 1:2) {
    use <- pairs[match == method & screen == batch & selection == "ac20"]
    held <- c(3L - batch, 5L - batch)
    base <- gene_gaps(primary, held)
    chosen <- gene_gaps(use, held)
    same_genes <- base[match(chosen$gene, gene)]
    difference <- subtract_genes(same_genes, chosen)
    groups <- list(full = base, same_genes = same_genes, matched = chosen, change = difference)
    name <- paste0(method, "_screen", batch)
    for (group in names(groups)) {
        effects[[paste(name, group)]] <- summary_by_gene(groups[[group]], name, group)
        records[[paste(name, group)]] <- groups[[group]]
    }
}
results <- rbindlist(effects)
print(results[feature %in% c("T", "ac20") & screen != "all"])
saveRDS(records, file.path(out, "local_gene_contrasts.rds"))
write_precise(results, file.path(out, "local_checks.tsv"))
cat("Saved gene-level restrictions and independently calculated gap changes in", out, "\n")
