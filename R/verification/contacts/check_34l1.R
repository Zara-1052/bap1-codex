# Rscript verification/contacts/check_34l1.R
# Check all 20 relabelings, the direction of each result, full cell
# labels and crossing of each age stratum's ten-row threshold.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
checks <- list(
    grid = check_axis_table("age_pc1_grid.tsv", c("early","adult"), tolerance = 1e-12),
    relabel = check_axis_table("age_pc1_relabel.tsv", c("stage","y","ctrl_ix"), "observed", tolerance = 1e-12, signs = "rho"),
    matched = check_axis_table("age_pc1_stratified.tsv", c("stratification","x"), tolerance = 1e-12))
pd <- reticulate::import("pandas", convert = FALSE)
d <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet")))[ncg >= 10L]
bin <- function(field, groups) {
    x <- pd$Series(d[[field]])
    as.integer(array_from_file(pd$qcut(x, as.integer(groups), labels = FALSE)$to_numpy())) + 1L
}
key <- c("chrom","start","end")
coords <- d[, ..key]
analysis <- readRDS(file.path(axis_tables,"age_pc1_groups.rds"))
reference <- cbind(coords, early = bin("P13_change",5), adult = bin("adult_change",5))
checks$bins <- check_columns(analysis$grid, reference, "age quintiles", key)
strata <- cbind(coords, early = bin("P13_meanpc",10), adult = bin("adult_meanpc",10), ref = bin("nref",5))
strata[, age_by_age_PC1 := .N, by = .(early,adult)]
strata[, PC1_and_CpG := .N, by = .(early,adult,ref)]
strata[, PC1_CpG_and_chr := .N, by = .(early,adult,ref,chrom)]
checks$strata <- check_columns(analysis$strata,strata,"strata",key)
write_comparisons(checks,"34l1.tsv")
