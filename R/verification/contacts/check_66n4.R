# Rscript verification/contacts/check_66n4.R
# Exact library labels, lengths and counts. Allow 1e-12 absolute for
# binary64 log ratios and 5.1e-9 relative on the printed fit summaries.
# Compare every discrete allocation fraction at the numerator scale.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
fields <- c("assay","group","subset","span","counting")
files <- list(GST_bam_qc.tsv = "track",GST_length_distribution.tsv.gz = c("track","bp"),
       fragment_counts.tsv.gz = c(fields,"kind","track"),fragment_library_ratios.tsv.gz = c(fields,"track"),
       fragment_contrasts.tsv = c(fields,"stage","batch"))
checks <- list()
for (file in names(files)) {
    a <- fread(file.path(out,file),integer64 = "character")
    b <- fread(file.path(old,file),integer64 = "character")
    # Hash the original source scripts independently. They are not
    # described as the programs that regenerated these R observations.
    if (file == "GST_bam_qc.tsv") {
        script <- "../investigations/noncg/code"
        stopifnot(all(b$cpp_sha == digest::digest(file = file.path(script,"read_fragments.cpp"),algo = "sha256")),
                 all(b$script_sha == digest::digest(file = file.path(script,"extract_fragments.py"),algo = "sha256")))
        b[, c("script_sha","cpp_sha") := NULL]
    }
    key <- files[[file]]
    integral <- grepl("^GST|fragment_counts",file)
    checks[[file]] <- check_columns(a,b,file,key,tolerance = if (integral) 0 else 1e-12,
           relative = if (file == "fragment_contrasts.tsv") 5.1e-9 else 0,
           exact = c("label","n_interval","width","n_frags","total_events","replicate","n_ctrl","n_mut","df",
                     "n_batch_perm","n_pair_perm"))
    if (file == "fragment_contrasts.tsv") {
        z <- merge(a,b,by = key)
        for (name in c("diff_log2ratio","ci95_low","ci95_high")) stopifnot(identical(sign(z[[paste0(name,".x")]]),sign(z[[paste0(name,".y")]])))
        stopifnot(all(round(z$two_sided_batch_permutation.x*z$n_batch_perm.x) == round(z$two_sided_batch_permutation.y*z$n_batch_perm.y)),
                  all(round(z$two_sided_pair_swap.x*z$n_pair_perm.x) == round(z$two_sided_pair_swap.y*z$n_pair_perm.y)))
    }
}
write_comparisons(checks,"66n4.tsv")
