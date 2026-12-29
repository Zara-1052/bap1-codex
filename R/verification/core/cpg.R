# Rscript verification/core/cpg.R
source("verification/core/compare.R")
source("shared/formats.R")
# Every integer thousandth, including each missing call, must match exactly.
# Allow 2e-15 absolute for the summary fractions written to text, a few
# decimal rounding units at values between 0 and 1.
root <- Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained")
summary_check <- compare_tables("01_measurements/tables/cg_completeness.tsv",
  "../results/core/cg_completeness.tsv", "common_support",
  numeric_fields = c("mean_mc", "mean_hmc", "common_mc", "common_hmc"), atol = 2e-15)
save_comparison(summary_check, "verification/core/cpg_summary.tsv")
checks <- lapply(paste0("chr", 1:19), function(chr) {
  new <- readRDS(file.path("01_measurements/sites", paste0(chr, ".rds")))
  old <- read_npz(file.path(root, "cg", paste0(chr, ".npz")))
  stopifnot(identical(dimnames(new$milli)[[2]], old$sample_id),
            identical(dim(old$rates), dim(new$milli)), identical(new$pos, old$pos))
  old$rates[old$rates < 0] <- NA_integer_
  unequal <- xor(is.na(new$milli), is.na(old$rates)) |
    (!is.na(old$rates) & !is.na(new$milli) & new$milli != old$rates)
  if (any(unequal)) {
    i <- which(unequal, arr.ind = TRUE)[1, ]
    cat(chr, new$pos[i[1]], old$sample_id[i[2]], c("mc", "hmc")[i[3]], "\n")
  }
  record <- data.frame(chrom = chr, n_sites = length(new$pos), n_common = sum(new$common),
    n_values = length(new$milli), observed_zero = sum(new$milli == 0L, na.rm = TRUE),
    missing = sum(is.na(new$milli)), differences = sum(unequal),
    mask_changes = sum(new$common != complete.cases(old$rates[, , 1])))
  print(record)
  record
})
results <- do.call(rbind, checks)
data.table::fwrite(results, "verification/core/cpg_sites.tsv", sep = "\t")
print(colSums(results[-1]))
stopifnot(!any(results$differences > 0 | results$mask_changes > 0))
