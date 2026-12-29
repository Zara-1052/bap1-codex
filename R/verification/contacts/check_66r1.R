# Rscript verification/contacts/check_66r1.R
# Compare all six source assays at the stage exported by the laboratory.
# 1e-12 for binary64 summation and 15-digit serialization. All group
# identities, missingness and interval boundaries must be identical.
source("verification/contacts/compare.R")
lab <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
path <- file.path(lab,"57_ecker_peak_signal.tsv")
y <- fread(path,quote = "",na.strings = c("NA",""))
x <- readRDS("66_noncg/tables/legacy58/peak_signal.rds")
a <- check_columns(x,y,"Section 57 signals",tolerance = 1e-12,exact = c("start","end"))
write_comparisons(list(a),"66r1.tsv")
