# Rscript verification/contacts/check_34e.R
# Score ranks and their extreme-group assignments must remain stable.
# OLS intervals from R QR and statsmodels SVD allow 1e-10 plus the
# half-unit of the final printed digit in 10 significant figure files.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "34_regional/tables"
prior <- "../investigations/contacts/results"
a <- readRDS(file.path(out, "multi25_effects.rds"))
b <- read_parquet("/data2/codex/work/retained/contacts/multi25_effects.parquet")
checks <- list(effects = check_columns(a, b, "all effects", tolerance = 1e-12, relative = 1e-13))
for (field in grep("_response$", names(a), value = TRUE)) {
    bad <- which(sign(a[[field]]) != sign(b[[field]]))
    if (length(bad)) print(data.table(field, differences = length(bad), first = bad[1]))
}
keys <- list(samples.tsv = c("subset","track"), contrasts.tsv = c("subset","stage","mark"),
             correlations.tsv = c("measurement","score"), effects.tsv.gz = c("chrom","start","end"))
for (item in names(keys)) {
    file <- paste0("multi25_", item)
    x <- fread(file.path(out, file))
    y <- fread(file.path(prior, file))
    if ("q_across_all" %in% names(x)) {
        for (v in list(x, y)) v[, c("direction", "overall", "within") :=
                                    .(sign(contrast), q_across_all < .05, q_within_comparison < .05)]
    }
    checks[[file]] <- check_columns(x, y, file, keys = keys[[item]], tolerance = 1e-10, relative = 5e-10,
                   exact = c("n_case","n_other","n_ctrl","n_mut","n","nref","ncg","df"))
}
write_comparisons(checks, "34e.tsv")
