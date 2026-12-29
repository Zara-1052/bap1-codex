# Rscript verification/external/check_56sa1011.R
# Word counts and support totals for gains are exact. Rank-sensitive
# QR and normal systems both allow 1e-9 percentage points near zero.
source("verification/external/strand_audit.R")
checks <- list(audit_table("matching",c("measure","spec","weight","pair","score"),
                   c("common_weight","common_motifs","orig_first","orig_second")),
               audit_table("ordinal",c("design","pair","kind")))
tab <- read_tsv(file.path(strand_tables,"maintenance_designs.tsv"))
line <- grep("row-order vs ordinal",readLines("../reviews/strand_audit/logs/ordinal.log"),value=TRUE)
stopifnot(abs(cor(tab$row_order,tab$ordinal)-as.numeric(sub(".* ","",line)))<1e-12)
save_comparison(dplyr::bind_rows(checks),"verification/external/56sa1011.tsv")
