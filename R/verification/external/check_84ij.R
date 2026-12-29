# Rscript verification/external/check_84ij.R
# Require all omits, paired arm definitions and matrix hashes exactly.
# Allow 1e-10 for direct double matrix sums. For cross-solver checks
# see compare_84_fits.R. Require all interval zero crossings exactly.
source("verification/external/compare_84_fits.R")
tests <- fit_tests("pair","pairs")
ids <- c("contrast","step")
tests <- c(tests,result_tests("residual_fits",c("early_pair","pairs"),c(ids,"rot","fold")),
                 result_tests("residual_means",c("early_pair","pairs"),ids,c("rot","fold")),
                 result_tests("residual_intervals","pairs",c(ids,"zone","metric")))
x <- readRDS(file.path(audit_tables,"residual_omissions.rds"))
tests$omit <- compare_tables(x,capture("pairs","omit"),"omissions",c(ids,"rot","fold","zone","omit"),
                             c("F","M","CAC"),1e-10)
d <- read_tsv(file.path(fit_directory,"pair_balance.tsv.gz"))
by_fit <- read_tsv(file.path(audit_tables,"residual_fits.tsv"))
stopifnot(max(abs(tapply(d$standardized,d$fit,max)-by_fit$max_gap))<1e-12,max(d$standardized)<.01)
print(aggregate(cbind(min_ess,largest,max_gap)~contrast+step,by_fit,min))
print(aggregate(cbind(largest,max_gap)~contrast+step,by_fit,max))
save_comparison(do.call(rbind,tests),"verification/external/84ij.tsv")
