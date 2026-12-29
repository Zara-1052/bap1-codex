# Rscript verification/chromatin/check_20a.R from research/R
# Run and BioSample keys, age, dates, paths, sizes and assay labels must agree exactly.
source("verification/chromatin/compare_tables.R")
out <- "20_fragments/tables"
fr <- "../investigations/fragments/results"
public <- fread(file.path(out, "public_metadata.tsv"), colClasses = "character", na.strings = c("NA",""))
previous <- fread(file.path(fr, "public_metadata.tsv"), colClasses = "character", na.strings = c("NA",""))
compare_tables("20a_public", public, previous, c("run_accession", "sample_accession"))
local <- fread(file.path(out, "local_bams.tsv"), integer64 = "double")
for (tag in c("ATAC", "H3K27ac")) {
  observed <- local[assay == tag, .(assay, accession = run, name = sample,
                    genotype = ifelse(gt == "ctrl", "control", "mutant"), size, bam, order, bowtie,
                    public_pairs, age, sex, collection)]
  archived <- fread(file.path(fr, paste0(tag, "_sources.tsv")), integer64 = "double")
  compare_tables(paste0("20a_", tag), observed, archived[, names(observed), with = FALSE], "name")
}
v <- local[startsWith(sample, "variant_"),
           .(name = sample, track, mark, condition = gt, replicate = rep, flowcell_lane, bam, size, order, bowtie)]
v_ref <- fread("../investigations/variant/results/bam_metadata.tsv", integer64 = "double")
compare_tables("20a_variant", v, v_ref[, names(v), with = FALSE], "name")
p <- local[assay %in% c("Ring1B", "H3K27me3"),
           .(sample, stage, mark = ifelse(assay == "Ring1B", "ring", "me3"),
             condition = gt, rep = as.integer(sub(".*([0-9])$", "\\1", sample)),
             role, bam, bytes = size)]
compare_tables("20a_polycomb", p, "../investigations/polycomb/results/bam_sources.tsv", "sample")
jobs <- fread("../reviews/opus_audit/fix_rerun/results/jobs_all.txt", header = FALSE, col.names = c("bam", "library"))
lab <- local[stage == "P12" | assay == "Ring1B", .(bam)]
stopifnot(setequal(jobs$bam, lab$bam), nrow(jobs) == nrow(lab))
print(local[, .N, by = .(assay, stage, gt)])
