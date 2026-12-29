# Rscript verification/contacts/check_66q3.R
# The archived R exports contain 15 digits. Compare every region and
# its labels, fit, residual and assigned DMR. Numerical bounds allow
# 1e-12 plus 1e-11 relative for re-solving the original two-column fit.
source("verification/contacts/compare.R")
folder <- "66_noncg/tables/legacy56"
prior <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
files <- c(historical_annotated = "annotated",historical_candidates = "noncg_candidates",
           classes = "classification_summary",regression = "regression")
checks <- list()
for (tag in names(files)) {
    suffix <- if (startsWith(tag,"historical")) ".tsv.gz" else ".tsv"
    a <- fread(file.path(folder,paste0(tag,suffix)), na.strings = "NA")
    b <- fread(file.path(prior,paste0("56_mecp2_peak_", files[tag], ".tsv")),na.strings = "NA")
    checks[[tag]] <- check_columns(a,b,tag,tolerance = 1e-12,relative = 1e-11,
                     exact = c("Start","End","n","n_peaks"))
    if (startsWith(tag,"historical")) {
        correct <- fread(file.path(folder,paste0(sub("historical_","",tag),suffix)),na.strings = "NA")
        checks[[paste0(tag,"_unchanged")]] <- check_columns(correct,a,paste(tag,"unchanged fields"),
                                  fields = setdiff(names(a),"dmr_overlap"))
        cat(tag,nrow(a),sum(a$dmr_overlap != correct$dmr_overlap),"changed labels\n")
    }
}
write_comparisons(checks,"66q3.tsv")
