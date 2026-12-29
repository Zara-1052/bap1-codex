# Rscript verification/contacts/check_66f23.R
# Exact group identities, site and interval counts and missingness.
# Twelve-digit internal annotation and ten-digit output justify 1e-11
# absolute plus 5e-10 relative for sums, percentages and contrasts.
source("verification/contacts/compare.R")
old <- "../investigations/noncg/results"
out <- "66_noncg/tables"
groups <- readRDS(file.path(out,"pilot_groups.rds"))
d <- readRDS(file.path(out,"pilot_regions.rds"))
keys <- c("feature","subset","group","zone","context")
for (i in seq_len(nrow(groups))) {
    rows <- groups$indices[[i]] + 1L
    stopifnot(length(rows) == groups$n_interval[i], all(d$feature[rows] == groups$feature[i]))
    if (groups$feature[i] != "gene") stopifnot(all(d$group[rows] == groups$group[i]), !any(d$cre[rows]))
}
checks <- list()
for (entry in c("rates","deltas")) {
    file <- paste0("pilot_group_",entry,".tsv.gz")
    x <- fread(file.path(out,file))
    y <- fread(file.path(old,file))
    use <- if (entry == "rates") c(keys,"sample") else keys
    checks[[entry]] <- check_columns(x,y,entry,keys = use, tolerance = 1e-11, relative = 5e-10,
                    exact = c("n_interval","n_site"))
}
e <- fread(file.path(out,"pilot_left_edge.tsv"))
print(e[, .(emseq_change = max(abs(emseq_change_pp),na.rm = TRUE), wgbs_change = max(abs(wgbs_change_pp),na.rm = TRUE),
          emseq_sign = sum(sign(emseq_delta) != sign(emseq_delta_left), na.rm = TRUE),
          wgbs_sign = sum(sign(wgbs_delta) != sign(wgbs_delta_left), na.rm = TRUE))])
write_comparisons(checks,"66f23.tsv")
