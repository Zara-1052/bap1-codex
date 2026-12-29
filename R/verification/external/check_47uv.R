# Rscript verification/external/check_47uv.R
# Check direct source identifiers, all eligible genes, controls, signs
# after response inversion and all out-of-range counts. R and SciPy
# solves use binary64. Require 1e-10 absolute for amplification and
# one 10-digit step relative, 1e-14 absolute for input probabilities.
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
checks <- list()
files <- read_tsv(file.path(tables,"calibration_inputs.tsv"))
prior <- read_tsv(file.path(ref,"calibration_inputs.tsv"))
checks$sources <- compare_tables(files[-3,],prior[-3,],"same_source_files")
stopifnot(grepl("/50_assay_controls/tables/puc19_samples.tsv$",files$file[3]),
          identical(basename(files$file[3]),basename(prior$file[3])))
# The 50c exchange is newly generated. Verify every published value
# rather than treating the previous file digest as the R digest.
for (i in 1:3) {
  stopifnot(identical(digest::digest(file=files$file[i],algo="sha256"),files$digest[i]),
            identical(digest::digest(file=prior$file[i],algo="sha256"),prior$digest[i]))
}
checks$puc <- compare_tables(files$file[3],prior$file[3],"control_rates",
                          numeric_fields=c("mc_pct","hmc_pct","modc_pct","chg_pct","chh_pct"),atol=1e-14)
write_precise(rbind(files[3,],prior[3,]),"verification/external/47u_digests.tsv")
checks$input <- compare_tables(file.path(tables,"calibration_rates.tsv"),file.path(ref,"calibration_rates.tsv"),
       "input",numeric_fields=c("M_to_M","M_to_H","U_to_M","U_to_H","H_to_H","Ufiltered_to_M",
                                 "Ufiltered_to_H","Mraw_to_M","Mraw_to_H","Mraw_to_unknown"),atol=1e-14)
for (file in c("calibration.tsv.gz","calibration_sample.tsv.gz")) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  exact <- c("panel","metric","test","n","variant","h_to_m","sample","outside_simplex",
             "n_positive","positive_after_inversion")
  checks[[file]] <- compare_tables(x,y,file,numeric_fields=setdiff(names(x),exact),atol=1e-10,rtol=1e-9)
  if ("raw_mean" %in% names(x)) {
    signs <- function(x) as.data.frame(sign(as.matrix(x[c("raw_mean","expected_mean","inverse_mean","prediction_q2")])))
    checks$signs <- compare_tables(signs(x),signs(y),"signs")
  }
}
save_comparison(do.call(rbind,checks),"verification/external/47uv.tsv")
