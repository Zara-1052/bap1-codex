# From research/R in mariner_env run   Rscript verification/rna/check_19p_weights.R
source("verification/rna/check_table.R")
source("shared/formats.R")
fit <- readRDS("49_four_dna/tables/fits/genes_original_weights.rds")
old <- read_parquet("../investigations/four_dna/results/genes_original_weights.parquet")
keys <- read.delim("29_polycomb/tables/methyl/refit/methyl_keys_genes.tsv")
other <- read.delim("29_polycomb/tables/methyl/methyl_keys_genes.tsv")
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
check_policy <- function(label) {
  compare_sheet(as.data.frame(fit)[fit$policy == label, ],old[old$policy == label, ],label,
                c("landmark","train","policy"),atol = 1e-9,rtol = 1e-9,signed = arms)
}
checks <- rbind(check_policy("all"),check_policy("no_S8"),
                compare_sheet(keys,other,"polycomb_weights","landmark",atol = 1e-9,rtol = 1e-9,signed = arms))
write_checks(checks,"verification/rna/19p_weights.tsv")
