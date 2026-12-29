# Rscript verification/contacts/check_38h12.R
# Exact membership, order, fifths, signs, counts and individual position
# labels. Numerical tolerance as 38g3 for t quantiles and 13-digit tables.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
checks <- list()
keys <- c("gene_rank", "local", "mass", "fifth")
for (name in c("scale_fifths", "scale_fifths_terms", "scale_counts")) {
    tab <- paste0(name, ".tsv")
    a <- fread(file.path(out, tab))
    b <- fread(file.path(ref, tab))
    stopifnot(identical(names(a), names(b)))
    by <- switch(name, scale_fifths = c(keys, "mark", "stage"), scale_fifths_terms = keys,
                 scale_counts = c("reference", "timing", "pattern", "features"))
    discrete <- c("genes", "bins", "positive", "negative", "above_1", "below_minus_1", "both_pos", "both_neg",
                  "top", "n_top", "rest", "n_rest")
    if (name == "scale_fifths") for (d in list(a, b)) {
        d[, same_pool_decision := pool_lo > 0 | pool_hi < 0]
        d[, same_genomic_decision := lo > 0 | hi < 0]
        d[, signed := sign(mean)]
    }
    checks[[name]] <- check_columns(a, b, name, by, tolerance = 1e-10, relative = 1e-12,
                                     exact = c(discrete, "signed"))
}
genes <- readRDS(file.path(out, "scale_genes.rds"))
previous <- as.data.table(read_parquet(file.path(ref, "scale_genes.parquet")))
stopifnot(identical(names(genes), names(previous)))
checks$by_gene <- check_columns(genes, previous, "individual genes in order",
    tolerance = 1e-11, relative = 1e-12, exact = c("gene", "cc", "bins", "ac20_q", "P21ratio_q"))
columns <- grep("^[MHFTS](_b1|_b2|_P12)?$", names(genes), value = TRUE)
checks$signs <- check_columns(genes[, lapply(.SD, sign), .SDcols = columns],
    previous[, lapply(.SD, sign), .SDcols = columns], "gene signs")
# Repeat every selected sign decision directly from the archived individual
# measurements, with no reliance on agreement of aggregate counts.
labels <- fread(file.path(out, "direction_membership.tsv.gz"))
for (ranking in c("ac20", "P21ratio")) {
    y <- previous[local == ranking & mass == "equal"]
    z <- labels[reference == ranking]
    y <- y[match(z$gene, gene)]
    stopifnot(all(y$gene == z$gene), all(z$top == (y[[paste0(ranking, "_q")]] == 5L)))
    pos <- function(mark, direction) {
        s <- direction * ifelse(z$pattern == "expected", 1, -1)
        all <- y[[mark]] * s > 0
        recur <- y[[paste0(mark, "_b1")]] * s > 0 & y[[paste0(mark, "_b2")]] * s > 0
        young <- y[[paste0(mark, "_P12")]] * s > 0
        ifelse(z$timing == "P12", young, ifelse(z$timing == "adult", all, recur))
    }
    H <- pos("H", 1)
    F <- pos("F", -1)
    T <- pos("T", 1)
    independent <- data.table(H, F, T, H_and_F = H & F, H_and_T = H & T, all_three = H & F & T)
    checks[[ranking]] <- check_columns(z, independent, paste(ranking, "recurrence decisions"))
}
plotted <- fread(file.path(out, "gene_fifths_plot.tsv"))
retained <- fread(file.path(ref, "scale_fifths.tsv"))[
    gene_rank == "ac20" & local == "ac20" & mass == "equal" & fifth > 0 &
    mark %in% c("H", "F", "T") & stage %in% c("adult", "P12")]
retained[, measure := c(H = "5hmCG", F = "5hmCG share", T = "Total modified CG")[mark]]
checks$plot <- check_columns(plotted, retained, "gene fifths plot", c(keys, "mark", "stage"),
    tolerance = 1e-10, relative = 1e-12, exact = discrete)
write_comparisons(checks, "38h12_fifths.tsv")
