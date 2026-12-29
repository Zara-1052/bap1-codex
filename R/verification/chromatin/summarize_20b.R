# Rscript verification/chromatin/summarize_20b.R from research/R
# Reconcile the full set of independently checked libraries after chunked runs.
# All paired tables are rehashed here so a stale report cannot silently replace
# a new calculation or a different archive.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_pairs"))
out <- "20_fragments/tables"
checks <- "verification/chromatin/paired"
dir.create(checks, recursive = TRUE, showWarnings = FALSE)
labs <- fread(file.path(out, "local_bams.tsv"))
jobs <- fread("../reviews/opus_audit/fix_rerun/results/jobs_all.txt", header = FALSE,
              col.names = c("bam", "library"))

verified <- rbindlist(lapply(file.path(checks,paste0(labs$sample,".tsv")),fread))
stopifnot(setequal(verified$sample,labs$sample),all(verified$records_different==0L),
          !anyDuplicated(verified,by=c("sample","version")))
for (i in seq_len(nrow(labs))) {
  k <- labs$sample[i]
  z <- verified[sample == k]
  stopifnot(all(z$regenerated_md5 == unname(tools::md5sum(file.path(pair_dir,paste0(k,".parquet"))))))
  expected <- if (labs$assay[i] == "H2AK119ub") character() else "both_mates"
  if (labs$bam[i] %in% jobs$bam) expected <- c(expected,"historical_positive_tlen","corrected_all")
  stopifnot(all(expected %in% z$version))
  for (kind in expected) {
    source_dir <- switch(kind, both_mates = if (labs$assay[i] %in% c("Ring1B","H3K27me3"))
                             "polycomb/bam_fragments" else "fragments/original",
                         historical_positive_tlen = "opus/fragments_halfpair_superseded",
                         corrected_all = "opus/fragments")
    item <- z[version == kind]
    stopifnot(unname(tools::md5sum(file.path(retained,source_dir,item$reference))) == item$md5)
  }
}
print(verified[, .(libraries = .N, total = sum(as.numeric(rows)), differences = sum(records_different)), by = version])
fwrite(verified, "verification/chromatin/20b_fragments.tsv", sep = "\t")
qc <- rbindlist(lapply(file.path(out, "bam_counts", paste0(labs$sample, ".tsv")), fread), fill = TRUE)
local <- rbindlist(lapply(c(file.path("../investigations/fragments/results", paste0(c("H3K27ac","ATAC"), "_bam.tsv")),
                          file.path("../investigations/variant/results", paste0(c("z","zac","zub"), "_pairs.tsv"))),
                        fread, integer64 = "double"))
observed <- qc[sample %in% local$name, .(name = sample, all_pairs, proper, autosomes, mapq30,
                                        sex_x, sex_y, disagree_tlen, median_length)]
compare_tables("20b_local", observed, local[, names(observed), with = FALSE], "name")
pc <- fread("../investigations/polycomb/results/bam_verified.tsv", integer64 = "double")
observed <- qc[sample %in% pc$sample,
               .(sample, records, proper_target = autosomes + sex_x + sex_y, autosomes,
                 mapq30, sex_x, sex_y, tlen_disagree = disagree_tlen, span_median = median_length)]
compare_tables("20b_polycomb", observed, pc[, names(observed), with = FALSE], "sample")
v <- fread("../investigations/variant/results/bam_metadata.tsv", integer64 = "double")
compare_tables("20b_variant", qc[sample %in% v$name, .(name = sample, aligned_records = records, unmapped)],
               v[, .(name, aligned_records, unmapped)], "name")
old <- fread("../reviews/opus_audit/fix_rerun/results/fragments_validation.tsv")
rechecked <- verified[version == "corrected_all"]
previous <- old[match(rechecked$reference, library)]
initial <- verified[version == "historical_positive_tlen"]
stopifnot(all(rechecked$md5 == previous$md5_new),
          all(rechecked$md5 == previous$md5_auditor),
          all(initial$md5 == old$md5_old[match(initial$reference,old$library)]))
cat("Verified full, historical and auditor digests against the fix_rerun receipt\n")
observed <- qc[bam %in% jobs$bam,
               .(bam, rows_old = historical, rows_new = read1, q30_old = historical_q30,
                 q30_new = read1_q30, ratio_rows = historical / read1,
                 ratio_q30 = historical_q30 / read1_q30, tlen_pos_new = historical)]
# Historical percentages were printed to exactly six decimal places.
compare_tables("20b_halfpair", observed, old[, names(observed), with = FALSE], "bam",
               c("ratio_rows","ratio_q30"), atol = 5.00001e-7)
stopifnot(all(observed$ratio_rows >= .497 & observed$ratio_rows <= .503))
observed[, recovered := rows_new - rows_old]
print(observed[, .(lost_min = min(1 - ratio_rows), lost_max = max(1 - ratio_rows),
                  recovered = sum(recovered), retained = sum(rows_old))])
fwrite(observed, "verification/chromatin/20b_halfpair_consequence.tsv", sep = "\t")
