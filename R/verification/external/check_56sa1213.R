# Rscript verification/external/check_56sa1213.R
# The support-specific historical fit can be less well conditioned.
# Insist on 1e-9 percentage points, and check every interval decision.
source("verification/external/strand_audit.R")
keys <- c("measure","pair","metric")
checks <- list(audit_table("context",keys),
  audit_table("bias_correlations",c("pair","scope")),
  audit_table("unweighted_context",keys,folder=strand_history,ref=replay),
  audit_table("weighted_context",keys,folder=strand_history,ref=replay),
  audit_table("reconciliation",c("pair","score","measure"),atol=1e-10,rtol=1e-12))
# Each chromosome fold has the opposite array parity from its numeric
# chromosome name. Verify the explicitly labeled diagnostic in R.
label <- read_tsv(file.path(strand_tables,"chromosome_correlations.tsv"))
prior <- read_tsv(file.path(audit_reference,"bias_correlations.tsv"))
stopifnot(max(abs(label$A_chr_odd-prior$A_even),abs(label$A_chr_even-prior$A_odd))<1e-12)
save_comparison(dplyr::bind_rows(checks),"verification/external/56sa1213.tsv")
