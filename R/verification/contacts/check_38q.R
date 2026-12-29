# Rscript verification/contacts/check_38q.R
# All pair IDs, bin starts, screen choices and all sign counts exact.
# Allow absolute 1e-10 plus 1e-12 relative for the 13-digit measurements,
# weighted tail averages and chromosome intervals.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
checks <- list()
actual <- readRDS(file.path(out, "selection_pairs.rds"))
prior <- as.data.table(read_parquet(file.path(ref, "selection_pairs.parquet")))
id <- c("scope", "selection", "match", "screen", "gene", "i", "j")
checks$pairs <- check_columns(actual, prior, "local position memberships", id)
checks$order <- check_columns(actual, prior, "local pair order")
keys <- list(local_effects = c("scope", "selection", "match", "screen", "feature", "side"),
             local_checks = c("screen", "group", "feature"))
for (name in names(keys)) {
    file <- paste0(name, ".tsv")
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    stopifnot(setequal(names(x), names(y)))
    for (d in list(x, y)) d[, outside := lo > 0 | hi < 0]
    checks[[name]] <- check_columns(x, y, name, keys[[name]], tolerance = 1e-10, relative = 1e-12,
                                    exact = c("genes", "positive", "negative", "above1", "below1"))
}
first <- fread(file.path(out, "local_effects.tsv"))[scope == "all" & selection == "ac20" &
    match %in% c("close", "tight") & side == "difference"]
first[, screen_name := paste0(match, "_screen", screen)]
second <- fread(file.path(out, "local_checks.tsv"))[group == "matched"]
second[, screen_name := screen]
shared <- c("T", "H", "F", "M", "ac20", "d_adult_ub", "d_adult_ac")
checks$screen <- check_columns(first[feature %in% shared], second[feature %in% shared],
    "two held-out implementations", c("screen_name", "feature"), fields = c("genes", "estimate", "lo", "hi"),
    tolerance = 1e-7, exact = "genes")
write_comparisons(checks, "38q_local.tsv")
