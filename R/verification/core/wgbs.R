# Rscript verification/core/wgbs.R
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1)
base <- "01_measurements/tables"
old <- "../results/core"
# Integer coverage and dyad assignments must be exact. The retained text
# for excluded calls has decimal percentages. Allow 1e-12 percentage point
# for two serializations of those same values.
checks <- rbind(
 compare_tables(file.path(base, "wgbs_samples.tsv"), file.path(old, "wgbs_samples.tsv"), "sources"),
 compare_tables(file.path(base, "wgbs_qc.tsv"), file.path(old, "wgbs_qc.tsv"), "calls", c("sample_id", "chrom")),
 compare_tables(file.path(base, "wgbs_off_reference.tsv.gz"), file.path(old, "wgbs_off_reference.tsv.gz"),
                "excluded", c("sample_id", "chrom", "start"), "percent", 1e-12))
save_comparison(checks, "verification/core/wgbs.tsv")
root <- Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained")
result <- lapply(paste0("chr", 1:19), function(chr) {
  new <- readRDS(file.path("01_measurements/wgbs", paste0(chr, ".rds")))
  old <- read_npz(file.path(root, "wgbs", paste0(chr, ".npz")))
  stopifnot(identical(new$pos, old$pos), identical(dimnames(new$counts)[[2]], old$samples),
            identical(dim(new$counts), dim(old$counts)))
  difference <- abs(new$counts - old$counts)
  if (any(difference > 0)) print(head(which(difference > 0, arr.ind = TRUE)))
  data.frame(chr, tested = length(difference), different = sum(difference > 0), max_abs = max(difference))
})
results <- do.call(rbind, result)
data.table::fwrite(results, "verification/core/wgbs_sites.tsv", sep = "\t")
print(colSums(results[-1]))
stopifnot(all(results$different == 0))
