# Rscript verification/external/check_80c.R
source("verification/core/compare.R")
a <- read_tsv("80_discordance/tables/marks.tsv")
b <- read_tsv("../investigations/discordance/results/marks.tsv")
b$expected[b$expected==""] <- NA_character_
test <- compare_tables(a,b,"assay metadata")
save_comparison(test,"verification/external/80c.tsv")
