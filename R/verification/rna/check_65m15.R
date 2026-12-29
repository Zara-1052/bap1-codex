# From research/R   Rscript verification/rna/check_65m15.R
source("verification/rna/meth_context_checks.R")
d <- read4("sex_autosomal_models.rds")
analysis <- file.path(capture4,"analysis")
raw <- read4("ols.parquet",analysis)
stats <- list()
stats$ols <- compare_sheet(d[names(raw)],raw,"unmoderated OLS before printing",atol=1e-9,rtol=1e-9,
              hits=character(),signed=c("male_minus_female_pp","genotype_pp","t_sex_ols4"))
for (file in c("sex_autosomal_ols.tsv","sex_autosomal_top.tsv","chrY_rows.tsv","cgi_sex_limma_hits.tsv")) {
  old <- read4(file,old4)
  z <- read4(file)[names(old)]
  if (file %in% c("sex_autosomal_top.tsv","chrY_rows.tsv")) z <- print_fields(z,4)
  stats[[file]] <- compare_sheet(z,old,file,signed=c("male_minus_female_pp","genotype_pp","t_sex_ols4"),
                                atol=1e-12,rtol=1e-12)
}
y <- read4("chrY_locations.tsv")
bed <- read4("v1_chrY_rows.tsv",verify4)
order <- order(match(y$context,context_label(contexts)),match(y$mark,marks))
stats$y <- compare_sheet(y[order,names(bed)],bed,"Y membership and PAR",hits="q")
qr <- d[d$available,]
stopifnot(all((qr$p_qr<.001)==(qr$p_sex_ols4<.001)),all((qr$p_qr<.01)==(qr$p_sex_ols4<.01)))
cat(nrow(qr),"estimable OLS rows. Largest p difference",max(abs(qr$p_qr-qr$p_sex_ols4)),
    "largest t difference",max(abs(qr$t_qr-qr$t_sex_ols4)),"\n")
write_precise(subset(d,!available & is.finite(p_sex_ols4)),
              file.path(audit4,"65m15_singular.tsv.gz"))
finish4(stats,"15")
