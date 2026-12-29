# Rscript verification/contacts/check_66q3_features.R
# Test exact downstream columns at the saved 66g2 precision for both
# the original and corrected annotation table. DMR labels never enter.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "66_noncg/tables/legacy56"
official <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
         "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
old <- fread(file.path(official,"56_mecp2_peak_annotated.tsv"))
new <- fread(file.path(out,"annotated.tsv.gz"))
fields <- c("Chr","Start","End","Fold","FDR","cg_mc_log2fc","mecp2_class","cg_class","residual")
for (field in c("Fold","FDR","cg_mc_log2fc","residual")) {
    old[, (field) := float32(get(field))]
    new[, (field) := float32(get(field))]
}
write_comparisons(list(check_columns(new, old, "66g2 complete annotation fields",fields = fields)), "66q3_features.tsv")
