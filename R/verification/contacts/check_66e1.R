# Rscript verification/contacts/check_66e1.R
# Exact all rows and join multiplicities. Twelve-digit assay estimates
# allow 5e-12 relative error at the decimal output boundary.
source("verification/contacts/compare.R")
old <- "../investigations/noncg/results"
out <- "66_noncg/tables"
d <- readRDS(file.path(out,"pilot_regions.rds"))
original <- fread(file.path(old, "pilot_regions.tsv.gz"))
stopifnot(identical(d$row, seq_len(nrow(d)) - 1L))
# The deep gene file was regenerated and checked independently in 66a–c.
# Check its annotation here and compare the other 15 inputs by digest.
source <- fread(file.path(old, "region_inputs.tsv"))
inputs <- fread(file.path(out, "pilot_region_inputs.tsv"))
estimate <- c("FDR","Fold","Conc_ctrl","Conc_mut")
checks <- list(
   check_columns(inputs, source[basename(path) != "deep_gene.tsv.gz"], "inputs", keys = "path"),
   check_columns(d,original,"all interval labels", fields = setdiff(names(original),estimate)),
   check_columns(d,original,"all test values", fields = estimate, relative = 5.01e-12))
excluded <- fread(file.path(out,"pilot_p12_exclusions.tsv"))
stopifnot(nrow(excluded) == 22L, sum(!is.na(excluded$start)) == 1L, excluded[!is.na(start), start] == 70502974L,
          excluded[is.na(start) & group == "invariant", .N] == 20L)
old_failure <- readLines("../investigations/noncg/logs/pilot_regions.log")
stopifnot(any(grepl("assert not p12.duplicated", old_failure, fixed = TRUE)))
write_comparisons(checks,"66e1.tsv")
