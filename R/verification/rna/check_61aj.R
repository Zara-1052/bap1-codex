# From research/R in mariner_env   Rscript verification/rna/check_61aj.R
source("verification/rna/state_tables.R")
source("61_state_mixture/entropy_balance.R")
source("61_state_mixture/recovery_limits.R")
x <- c(.3,.2,1,0,0,9,.75,4)
y <- c(0,1,.1,2.5,0,.8,30,1)
for (f in c(1,1.1,4,100)) {
  candidates <- as.matrix(expand.grid(rep(list(c(1,f)),length(x))))
  scores <- (candidates%*%x)/(candidates%*%y)
  stopifnot(abs(recovery_cutoff(x,y,TRUE)(f)$value-max(scores))<1e-11,
            abs(recovery_cutoff(x,y,FALSE)(f)$value-min(scores))<1e-11)
}
cat("Confirmed both extrema by exhaustive enumeration on all eight locations\n")
write_checks(rbind(check61("recovery_extremes.tsv",fitted=TRUE),
                   check61("recovery_calibrated.tsv",fitted=TRUE)),
             "verification/rna/61aj.tsv")
