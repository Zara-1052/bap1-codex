# Rscript verification/contacts/check_91h.R
source("verification/contacts/compare.R")
d <- "91_alignment/tables"
ref <- "../reviews/opus_audit/align_filters"
z <- fread(file.path(d,"parity_columns.tsv"))
a <- fread(file.path(d,"parity_first.tsv"))
b <- fread(file.path(d,"parity_second.tsv"))
for (v in names(a)[vapply(a,is.numeric,TRUE)]) set(a,j=v,value=round(a[[v]]*1000)/1000)
for (v in names(b)[vapply(b,is.numeric,TRUE)]) set(b,j=v,value=round(b[[v]],4))
# Fraction denominators and inferred units are exact. File serialization
# can change a last bit in unrounded decimal proportions.
checks <- list(check_columns(z[n_sites>=100],fread(file.path(ref,"results/diffbind_parity_scan.tsv")),
                    "library-level integer recovery",keys=c("run","column"),tolerance=1e-15,
                    exact=c("unit_k","n_sites","median_raw")),
    check_columns(a,fread(file.path(ref,"results/diffbind_parity_scan_by_run.tsv")),
                    "first parity labels",keys="run"),
    check_columns(b,fread(file.path(ref,"verify/results/parity_check.tsv")),
                    "alternative parity statistics",keys="table"))
write_comparisons(checks,"91h.tsv")
