# Rscript verification/contacts/check_92d.R
source("verification/contacts/compare.R")
out <- "92_provenance/tables/time"
audit <- "../reviews/opus_audit/code_main"
v <- file.path(audit,"verify/results")
read <- function(f) fread(file.path(out,paste0(f,".tsv")))
# 24 used independent whole-track integrals, so allow 1e-10 in the
# log-scale means. Require 1e-11 for count-based logarithmic summaries.
checks <- list(check_columns(read("panel_A_scale"),fread(file.path(audit,"results/panelA_averaging.tsv")),
                  "class averaging",keys=c("date","class"),tolerance=1e-10),
    check_columns(read("panel_D_variants"),fread(file.path(audit,"results/panelD_audit_original_counts.tsv")),
                  "five decile schemes",keys=c("q","version"),tolerance=1e-11))
for (file in c("estimators_panelD","estimators_splits","estimators_summary")) {
    prior <- fread(file.path(v,paste0(file,".tsv")))
    key <- switch(file,estimators_panelD="decile",estimators_summary="group",NULL)
    checks[[file]] <- check_columns(read(file),prior,file,keys=key,tolerance=1e-11,
             exact=if (file=="estimators_splits") "n" else character())
}
a <- read("ac_level_check")
b <- readLines(file.path(audit,"verify/logs/small_checks.log"))
z <- fread(text=paste(b[5:14],collapse="\n"),sep=" ",header=FALSE,col.names=names(a))
checks$level <- check_columns(as.data.table(round(as.matrix(a),4)),z,"reused level strata",keys="q")
stopifnot(max(abs(read("panel_A_scale")$exact_residual))<1e-13)
write_comparisons(checks,"92d.tsv")
