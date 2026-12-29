# Rscript verification/external/check_46a.R
# Site and peak decisions must agree exactly. Retain the same decimal
# parser allowance as in the source panels verified in chapter 03.
source("verification/core/compare.R")
x <- readRDS("46_ring_dna/tables/peaks.rds")
y <- read_tsv("../investigations/ring_dna/results/anchors.tsv.gz")
decimal <- grep("Fold$|FDR$|Conc_(ctrl|mut)$",names(x),value=TRUE)
save_comparison(compare_tables(x,y[names(x)],"ring_and_ub",numeric_fields=decimal,atol=1e-16,rtol=1e-14),
                "verification/external/46a.tsv")
