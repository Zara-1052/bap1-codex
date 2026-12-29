# From research/R run   Rscript verification/rna/check_18i.R
source("verification/rna/local_checks.R")
key <- c("early","late","subset","design")
checks <- rbind(local_sheet("balanced_effects.tsv.gz",c(key,"metric","group"),fit = TRUE),
                local_sheet("balanced_pairs.tsv.gz",c(key,"pair","metric","group"),fit = TRUE),
                local_sheet("balance_diagnostics.tsv.gz",c(key,"pair","metric"),fit = TRUE),
                local_sheet("balance_weights.tsv.gz",c(key,"pair","site_id"),fit = TRUE))
write_checks(checks,file.path(v,"18i.tsv"))
