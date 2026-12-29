# Rscript verification/contacts/check_92h2.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/identity"
b <- fread("../reviews/opus_audit/code_main/results/track_identity_peakmeans_weak.tsv",
           colClasses=list(character=c("assumed_date","best_date")))
a <- fread(file.path(d,"peak_best.tsv"),colClasses=list(character=c("assumed_date","best_date")))
# Native BigWig decoder in both. R and NumPy reductions of 15–20 thousand
# double values should agree to 1e-11, retaining exact assignments and n.
checks <- list(check_columns(a[method=="native"],b,"initial track test",keys="track",
                            exact="n_peaks",tolerance=1e-11))
write_comparisons(checks,"92h2.tsv")
