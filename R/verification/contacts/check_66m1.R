# Rscript verification/contacts/check_66m1.R
# Require all transferred coordinates, masks, 32-bit deltas, memberships
# and signs to match. Fold comes from the original decimal transfer, with
# 1e-13 allowed for the independently decoded binary64 value.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "66_noncg/spatial"
x <- readRDS(file.path(out,"intervals.rds"))
y <- read_parquet("/data2/codex/work/retained/noncg/spatial/intervals.parquet")
groups <- readRDS(file.path(out,"groups.rds"))
observed <- rbindlist(lapply(groups,"[[","info"))
old <- fread("../investigations/noncg/results/spatial_GST_libraries.tsv")
expected <- unique(old[,names(observed),with = FALSE])
fields <- c("core_mc","core_hmc","flank_mc","flank_hmc")
# The group table prints the shortest string recovering each single-precision value.
expected[, (fields) := lapply(.SD,float32),.SDcols = fields]
checks <- list(check_columns(x,y,"all selected",tolerance = 1e-13,exact = setdiff(names(y),"Fold")),
       check_columns(observed,expected,"groups",c("assay","group","subset"),
                  tolerance = 1e-12,exact = c("n",fields)))
write_comparisons(checks,"66m1.tsv")
