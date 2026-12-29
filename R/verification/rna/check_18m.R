# From research/R in mariner_env run   Rscript verification/rna/check_18m.R
source("verification/rna/local_checks.R")
source("shared/formats.R")
k <- c("split","direction","subset","contrast","design")
checks <- rbind(local_sheet("tile_balanced_effects.tsv.gz",c(k,"group","metric"),fit = TRUE),
    local_sheet("tile_balanced_pairs.tsv.gz",c(k,"pair","group","metric"),fit = TRUE),
    local_sheet("tile_balance_diagnostics.tsv.gz",c(k,"pair","covariate"),fit = TRUE),
    local_sheet("tile_primary_weights.rds",c("id","condition","design","pair","group"),fit = TRUE))
write_checks(checks,file.path(v,"18m.tsv"))
