# Rscript verification/contacts/check_66h2.R
# Counts including signs and locus coverage exact. Nine printed digits
# give 5e-9 relative error. Allow 1e-11 absolute summation differences.
source("verification/contacts/compare.R")
x <- fread("66_noncg/tables/pilot_pair_summary.tsv.gz")
y <- fread("../investigations/noncg/results/pilot_pair_summary.tsv.gz")
key <- c("feature","method","context","aggregation","subset","group")
exact <- grep("^n_|_sites$",names(y),value = TRUE)
tests <- list(check_columns(x,y,"matched and individual",key,tolerance = 1e-11, relative = 5e-9, exact = exact))
expected <- merge(x,y,by=key)
for (name in c("jack_chr_low","jack_chr_high","delta_pp")) {
    a <- expected[[paste0(name,".x")]]
    b <- expected[[paste0(name,".y")]]
    stopifnot(all(sign(a[is.finite(a)]) == sign(b[is.finite(b)])))
}
write_comparisons(tests,"66h2.tsv")
