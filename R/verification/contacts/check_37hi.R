# Rscript verification/contacts/check_37hi.R
# Map medians, means, rank correlations and selected pixels must match.
# Original locus and transcript files were rounded to 10 and 9 significant
# digits respectively. Use the corresponding half-unit relative bounds.
source("verification/contacts/compare.R")
reference <- "../investigations/nuclear/results"
out <- "37_nuclear/tables"
checks <- list()
files <- list(public_pixels.tsv = "sample", public_by_locus.tsv.gz = c("sample", "locus"),
              public_directions.tsv = c("comparison", "score", "group"),
              public_check.tsv = c("comparison", "score"))
if (Sys.getenv("HIC_CHECK_ETV_ONLY", "0") != "1") {
    files$public_seven.tsv.gz <- c("mask", "scale", "metric", "contrast", "comparison")
    files$transcript_checks.tsv <- c("mask", "group", "day", "score", "quantity")
    files$transcript_scores.tsv.gz <- character()
}
for (file in names(files)) {
    # The raw day-8 uniform-gene calculation splits an exact score tie
    # under the former BLAS order. Keep the direct comparison in 37h.tsv.
    a <- if (file == "public_check.tsv") fread("37_nuclear/historical/public_check_blas.tsv") else fread(file.path(out, file))
    b <- fread(file.path(reference, file))
    digits <- switch(file, public_by_locus.tsv.gz = 10L, transcript_scores.tsv.gz = 9L, NA_integer_)
    checks[[file]] <- check_columns(a, b, file, keys = files[[file]],
           tolerance = if (is.na(digits)) 1e-10 else 1e-12,
           relative = if (is.na(digits)) 1e-11 else 5 * 10^(-digits),
           exact = c("bin_id", "n", "measured_neg", "day"))
}
if (length(files) > 4L) {
    absent <- fread("37_nuclear/historical/absent_day8.tsv.gz")
    stopifnot(nrow(absent) == 334L, !any(absent$included),
              all(is.na(absent$ref_ctrl)), all(is.na(absent$ref_kd)))
}
write_comparisons(checks, if (length(files) > 4L) "37hi.tsv" else "37h_blas.tsv")
