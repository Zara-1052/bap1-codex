# Rscript verification/contacts/check_34t4.R
# Numerical agreement at 1e-9 accounts for QR versus SVD projections
# plus the ten-digit output. All directions and invalidity tests exact.
source("verification/contacts/axis_comparison.R")
checks <- list(
    precision = check_axis_table("joint_marks_precision.tsv",c("context","outcome","controls","K_set","variance"),
             signs = c("U_reliability","K_reliability","min_eigen","U_beta","K_beta","UK_r")))
write_comparisons(checks,"34t4.tsv")
