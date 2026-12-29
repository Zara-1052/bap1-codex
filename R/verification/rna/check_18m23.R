# From research/R run   Rscript verification/rna/check_18m23.R
source("verification/rna/local_checks.R")
k <- c("split","direction")
checks <- rbind(local_sheet("tile_raw_balanced_effects.tsv",c(k,"group","metric"),fit = TRUE),
   local_sheet("tile_raw_balance_support.tsv",c(k,"pair"),fit = TRUE),
   local_sheet("ac_balanced_effects.tsv",c(k,"subset","group","metric"),fit = TRUE),
   local_sheet("ac_balance_support.tsv",c(k,"subset","pair"),fit = TRUE))
write_checks(checks,file.path(v,"18m23.tsv"))
