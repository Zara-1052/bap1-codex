# Rscript verification/contacts/check_38h3.R
# Exact counts and matching cells, 1e-10 plus 1e-12 relative for weighted
# scores and pool intervals. Separately rederive the matching from archived
# individual exposures rather than accepting similar effective sample sizes.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
checks <- list()
for (name in c("fifth_samples.tsv.gz", "scale_overlap.tsv")) {
    a <- fread(file.path(out, name))
    b <- fread(file.path(ref, name))
    stopifnot(identical(names(a), names(b)))
    keys <- if (name == "scale_overlap.tsv") c("local", "gene_rank", "comparator", "width", "match", "which", "mark") else
        c("local", "gene_rank", "fifth", "quantity", "sample_id")
    for (d in list(a, b)) for (age in c("P12", "adult", "interaction")) {
        set(d, j = paste0(age, "_sign"), value = sign(d[[age]]))
        set(d, j = paste0(age, "_outside"), value = d[[paste0(age, "_lo")]] > 0 | d[[paste0(age, "_hi")]] < 0)
    }
    checks[[name]] <- check_columns(a, b, name, keys, tolerance = 1e-10, relative = 1e-12,
        exact = c("genes", "bins", "top_n", "other_n", "P12_sign", "adult_sign", "interaction_sign"))
}
d <- readRDS(file.path(out, "scale_exposures.rds"))
p <- as.data.table(read_parquet(file.path(ref, "scale_exposures.parquet")))
checks$exposure <- check_columns(d, p, "activity in each tail", c("local", "gene"), tolerance = 1e-11, relative = 1e-12)
members <- fread(file.path(out, "support_membership.tsv.gz"))
previous <- as.data.table(read_parquet(file.path(ref, "scale_genes.parquet")))[mass == "equal"]
by <- c("local", "gene_rank", "comparator", "width")
parts <- split(members, by = by)
for (x in parts) {
    score <- x$local[1]
    key <- x$gene_rank[1]
    prior <- previous[local == score]
    exposure <- p[local == score]
    stopifnot(all(prior$gene == exposure$gene), all(prior$gene == x$gene))
    fifth <- if (key == "adult_gc") 1 + 4 * exposure$top_RNA else prior[[paste0(key, "_q")]]
    top <- fifth == 5L
    other <- if (x$comparator[1] == "remaining") fifth < 5L else fifth == 4L
    high <- floor(exposure[[paste0("high_", score)]] / x$width[1])
    low <- floor(exposure[[paste0("low_", score)]] / x$width[1])
    group <- interaction(high, low, drop = TRUE)
    n_top <- ave(as.integer(top), group, FUN = sum)
    n_other <- ave(as.integer(other), group, FUN = sum)
    mass <- pmin(n_top, n_other)
    z <- data.table(gene = prior$gene, high, low, top, other, n_top, n_other, mass,
        wt_top = ifelse(top, mass / n_top, 0), wt_other = ifelse(other, mass / n_other, 0))
    stage <- paste(unlist(x[1, ..by]), collapse = " ")
    checks[[stage]] <- check_columns(x, z, stage, keys = "gene", tolerance = 1e-15,
        exact = setdiff(names(z), c("wt_top", "wt_other")))
}
write_comparisons(checks, "38h3_matching.tsv")
