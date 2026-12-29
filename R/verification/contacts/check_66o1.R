# Rscript verification/contacts/check_66o1.R
# Require identical modeled inputs and missingness. Allow 1e-13 for
# the independently decoded Fold column, not used in the design.
source("verification/contacts/compare.R")
source("shared/formats.R")
d <- readRDS("66_noncg/tables/calibration_loci.rds")
y <- read_parquet("../investigations/noncg/results/calibration_loci.parquet")
stopifnot(setequal(names(d),names(y)))
x <- fread("66_noncg/tables/spatial_GST_libraries.tsv")[assay == "atac" & group == "loss" &
                subset == "all" & stage == "adult" & role == "primary"]
for (zone in c("core","flank")) {
    values <- colMeans(as.matrix(d[direction == "loss",paste(zone,x$track,sep = "_"),with = FALSE]))
    stopifnot(max(abs(values-x[[zone]])) < 1e-6)
}
write_comparisons(list(check_columns(d,y,"GST calibration inputs",tolerance = 1e-13,
                    exact = setdiff(names(y),"Fold"))),"66o1.tsv")
