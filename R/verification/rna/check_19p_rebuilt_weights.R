# From research/R in mariner_env run   Rscript verification/rna/check_19p_rebuilt_weights.R
source("verification/rna/check_table.R")
source("shared/formats.R")
fit <- as.data.frame(readRDS("49_four_dna/connected/fits/genes_original_weights.rds"))
old <- read_parquet("../investigations/four_dna/results/genes_original_weights.parquet")
keys <- read.delim("29_polycomb/tables/methyl/connected/methyl_keys_genes.tsv")
earlier <- read.delim("29_polycomb/tables/methyl/methyl_keys_genes.tsv")
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
checks <- list()
for (label in c("all","no_S8")) {
  checks[[label]] <- compare_sheet(fit[fit$policy==label,],old[old$policy==label,],label,
     key=c("landmark","train","policy"),atol=1e-9,rtol=1e-9,signed=arms)
}
checks$keys <- compare_sheet(keys,earlier,"connected keys",key="landmark",
                             atol=1e-9,rtol=1e-9,signed=arms)
for (folder in c("rebuilt","rebuilt_fresh")) {
  values <- read.delim(file.path("19_long_genes/four_group",folder,"weight_differences.tsv"))
  stopifnot(nrow(values)==760L,all(values[arms]==0))
}
print(table(fit$policy))
write_checks(do.call(rbind,checks),"verification/rna/19p_rebuilt_weights.tsv")
