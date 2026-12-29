# Rscript verification/external/check_44d.R
source("verification/core/compare.R")
source("shared/formats.R")
candidate <- readRDS("44_valleys/tables/assignments.rds")
old <- read_parquet("../investigations/valleys/results/assignments.parquet")
save_comparison(compare_tables(candidate,old,"assignments",c("source","cut","i")),
                "verification/external/44d.tsv")
