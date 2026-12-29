# Rscript verification/contacts/check_34f.R
# Discrete fields and all classification decisions are exact. Allow
# only double precision error in decompositions and peak averages.
source("verification/contacts/compare.R")
source("shared/formats.R")
x <- readRDS("34_regional/tables/axis25.rds")
y <- read_parquet("/data2/codex/work/retained/contacts/axis25.parquet")
stopifnot(!anyDuplicated(x, by = c("chrom", "start", "end")))
integer <- c("nref", "ncg", "ntss", "start", "end", grep("(_n|_bp)$", names(y), value = TRUE))
checks <- list(table = check_columns(x, y, "axis", exact = c(integer, "adult_ub_response", "adult_change"),
                                     tolerance = 1e-12, relative = 1e-13))
write_comparisons(checks, "34f.tsv")
