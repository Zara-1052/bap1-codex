# 01_measurements/section_01d_release.R
# Which adult release accounts for the counts, including minor contigs?
# Unit: library and contig for the ledger, library and release for the check.
# Inputs: historical BioQC JSONs, section 01c count files and summaries.
# Outputs: 01_measurements/tables/{previous_coverage,coverage_ledger,source_check}*.tsv
# Working directory: research/R
# Rscript 01_measurements/section_01d_release.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
tables <- "01_measurements/tables"
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
paths <- list(
  run5 = file.path(repos, "mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/BioQC*/bio*.json"),
  late_output = file.path(repos, "early-modality/timecourse/outputs_CG_*_timecourse/Results/BioQC*/bio*.json"))
adult <- fread(file.path(tables, "summaries.tsv"))
sources <- fread(file.path(tables, "count_sources.tsv"))[sample_id %in% adult$sample_id]
stopifnot(nrow(sources) == 8)

# 1. Recover the integer count implied by the reported mean. The historical
# 'P60' field identifies the adult contrast, irrespective of collection dates.
inferred <- list()
for (version in names(paths)) {
  for (file in Sys.glob(paths[[version]])) {
    report <- jsonlite::read_json(file, simplifyVector = TRUE)
    n <- report$zarr_summary$num_contexts
    location <- sub(" .*", "", sub(".*--zarr-path ", "", report$provenance$command))
    stopifnot(n == 21908008, grepl("/late-output/", location, fixed = TRUE) == (version == "late_output"))
    x <- report$sample_coverages
    if (version == "late_output") x <- x[x$group == "P60", ]
    total <- x$mean_coverage * n
    if (any(abs(total - round(total)) >= 1e-5)) stop(file, " mean depth fails integer recovery")
    inferred[[file]] <- data.frame(sample_id = x$sample_id, release = version, num_contexts = n,
        mean = x$mean_coverage, inferred = round(total), dataset = location,
        source = substring(file, nchar(repos) + 2L), sha256 = digest::digest(file, file = TRUE, algo = "sha256"))
  }
}
previous <- rbindlist(inferred)
identities <- unique(previous[, .(sample_id, release, inferred)])
stopifnot(!anyDuplicated(identities, by = c("sample_id", "release")), nrow(identities) == 16L)
predicted <- dcast(identities, sample_id ~ release, value.var = "inferred")
print(predicted)

# 2. Stream the original files in order, independently of the indexed
# extraction in 01c. Include all contigs only for this identity check.
read_ledger <- function(path, id) {
  counts <- fread(cmd = paste("gzip -dc", shQuote(path)), header = FALSE, skip = 1L,
                  sep = "\t", select = c(1, 3:7), colClasses = list(character = 1),
                  col.names = c("contig", "num_modC", "num_mC", "num_hmC", "num_C", "num_total"))
  stopifnot(counts[, all(num_modC >= num_mC + num_hmC & num_total >= num_modC + num_C)],
            min(counts[, -1]) >= 0)
  records <- counts[, .(rows = .N, num_modC = sum(num_modC), num_mC = sum(num_mC),
                        num_hmC = sum(num_hmC), num_C = sum(num_C), num_total = sum(num_total)), by = contig]
  records[, sample_id := id]
  cat(id, nrow(records), "contigs\n")
  records
}
ledger <- rbindlist(Map(read_ledger, sources$path, sources$sample_id))
other <- ledger[!contig %in% as.character(1:19)]
full <- ledger[, .(cytosines = sum(num_modC + num_C), total = sum(num_total)), by = sample_id]
# Second route uses the newly aligned autosomal arrays. The contig outside
# the scientific analysis is still needed in this QC sum.
extra <- other[, .(other_c = sum(num_modC + num_C), other_all = sum(num_total)), by = sample_id]
packed <- merge(adult, extra, by = "sample_id")[,
   .(sample_id, cytosines = mod + unmodified + other_c, total = total + other_all)]

# 3. A zero residual across every library identifies a compatible source
# release. The total read field also counts reads outside the denominator.
release_check <- function(values) {
  d <- merge(predicted, values, by = "sample_id")
  stopifnot(nrow(d) == 8L)
  d[, `:=`(cytosines_minus_run5 = cytosines - run5,
           cytosines_minus_late_output = cytosines - late_output,
           total_minus_run5 = total - run5,
           total_minus_late_output = total - late_output)]
  d[]
}
direct <- release_check(full)
from_arrays <- release_check(packed)
print(direct)
stopifnot(isTRUE(all.equal(direct, from_arrays, check.attributes = FALSE)))
fwrite(previous, file.path(tables, "previous_coverage.tsv"), sep = "\t")
fwrite(ledger, file.path(tables, "coverage_ledger.tsv"), sep = "\t")
fwrite(other, file.path(tables, "coverage_ledger_other.tsv"), sep = "\t")
fwrite(direct, file.path(tables, "source_check.tsv"), sep = "\t")
fwrite(from_arrays, file.path(tables, "source_check_packed.tsv"), sep = "\t")
cat("Saved both release checks in", tables, "\n")
