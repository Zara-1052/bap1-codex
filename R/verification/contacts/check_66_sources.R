# Rscript verification/contacts/check_66_sources.R
# Record exact current and original digests, flag any changed inputs and
# repeat the final corrected-prescreen and fragment sanity tests.
source("verification/contacts/compare.R")
folder <- "../investigations/noncg/records/legacy"
out <- "66_noncg/tables"
original <- fread(file.path(folder,"sources.tsv"))
hash <- function(path) if (file.exists(path)) digest::digest(file = path,algo = "sha256") else NA_character_
original[, archive_sha := vapply(file.path(folder,archive),hash,"")]
original[, current_sha := vapply(path,hash,"")]
original[, changed := is.na(current_sha) | current_sha != sha256]
stopifnot(nrow(original) == 21L,all(original$archive_sha == original$sha256))
print(original[changed == TRUE])
write_precise(original,"verification/contacts/66_sources.tsv")

s <- fread(file.path(out,"puc19_summary.tsv"))
t <- fread(file.path(out,"puc19_summary_previous.tsv"))
checks <- check_columns(s,t,"corrected pUC19 screen","sample",fields = setdiff(names(s),"n_candidates"))
print(s[,lapply(.SD,sum),by = .(assay,genotype),.SDcols = c("pairs","n_positive","junction20","junction20_unique","left40","right40")])
q <- fread(file.path(out,"GST_bam_qc.tsv"))
stopifnot(nrow(q) == 30L,all(q$positive_tlen == q$negative_tlen),all(q$zero_tlen == 0L),all(q$inverted == 0L))
print(q[,.(positive = sum(positive_tlen),low = sum(low_mapq),unique_count = sum(unique_fragments),
            smallest = min(median_span),largest = max(median_span))])
write_comparisons(list(checks),"66_final.tsv")
