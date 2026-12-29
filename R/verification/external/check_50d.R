# Rscript verification/external/check_50d.R
# Exact sites, mask counts, integers, samples and hashes. Use 1e-10
# absolute for proportions and rescaled coverage (integer arithmetic
# followed by one division) and 1e-9 points for Welch t quantiles.
source("verification/core/compare.R")
tables <- Sys.getenv("BAP1_CONTROL_TABLES","50_assay_controls/tables")
ref <- "../investigations/assay_qc"
files <- list(em_inputs.tsv=c("reported","observed"),
             em_control_calls.tsv.gz=c("relative_coverage"),
             em_mask_samples.tsv=c("mean_site_pct","rate_pct"),
             em_mask_summary.tsv=c("ctrl_mean","mut_mean","delta_pp","lo","hi","mut_minus_ctrl_equal_site"),
             em_coverage_excess.tsv=c("observed_expected","coverage_excess","m_excess","excess_pct"))
checks <- list()
for (file in names(files)) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  checks[[file]] <- compare_tables(x,y,file,numeric_fields=files[[file]],
                          atol=if (file=="em_mask_summary.tsv") 1e-9 else 1e-10)
  if (file=="em_mask_summary.tsv") {
    signs <- function(x) as.data.frame(sign(x[files[[file]]]))
    checks$signs <- compare_tables(signs(x),signs(y),"interval_signs")
  }
}
save_comparison(do.call(rbind,checks),Sys.getenv("BAP1_EM_CHECK","verification/external/50d.tsv"))
