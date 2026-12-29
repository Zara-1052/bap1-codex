# Rscript verification/contacts/check_33d.R
# The earlier CSV is an unrounded decimal export. Separate fit and quantile
# arithmetic allow 1e-12 absolute error. All positions and counts are exact.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
earlier <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/exploratory/fig4_fixed_locus_and_buffering/results")
prior <- "../investigations/contacts/source"
loci <- readRDS(file.path(out, "prior_pc1.rds"))
v <- fread(file.path(earlier, "age_geno_table.csv"))
tests <- list(
    check_columns(loci, v, "all prior measurements", tolerance = 1e-14, exact = c("chrom", "start", "end", "A_at_P13", "k27me3")),
    check_columns(fread(file.path(out, "prior_pc1_interaction.tsv")),
                  fread(file.path(prior, "age_geno_interaction.csv")), "original mean", "cls",
                  tolerance = 1e-12, exact = "n_loci"),
    check_columns(fread(file.path(out, "prior_switch_recheck.tsv")),
                  fread(file.path(prior, "switch_heldout_recheck.csv")), "rotation medians", "scheme",
                  tolerance = 1e-12, exact = "n"))
write_comparisons(tests, "33d.tsv")
