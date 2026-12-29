# Rscript verification/contacts/check_34s3.R
# Check original pair and chromosome omissions, all term estimates and
# every sign assignment. The direct regression comparison uses 1e-10.
# Allow 1e-9 for covariance projection and standardized eigenvalue
# decomposition, plus the ten-digit file boundary. Count fields, valid
# cases and actual-label flags must match exactly.
source("verification/contacts/axis_comparison.R")
fields <- list(rna_precision.tsv = c("predictor","outcome","design","omit","RNA"),
    rna_precision_terms.tsv = c("predictor","term"),
    rna_precision_relabel.tsv = c("predictor","outcome","design","sign","RNA"),
    rna_precision_summary.tsv = c("predictor","outcome","design","RNA"))
checks <- sensitivity <- list()
for (file in names(fields)) {
    checks[[file]] <- check_axis_table(file,fields[[file]],exact = c("valid_of_128","ge_observed","actual"),
                   signs = c("partial_r","attenuation","observed_attenuation"))
    a <- fread(file.path(axis_tables,file))
    b <- fread(file.path(axis_tables,"zero_floor",file))
    sensitivity[[file]] <- check_columns(b,a,file,fields[[file]],tolerance = 1e-9,
                                          exact = c("valid_of_128","ge_observed","actual"))
}
write_comparisons(checks,"34s3.tsv")
write_comparisons(sensitivity,"34s3_floor.tsv")
