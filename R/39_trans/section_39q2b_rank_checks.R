# 39_trans/section_39q2b_rank_checks.R
# Did the earlier memory failure require any change to the test?
# Unit  one simulated family containing ties and optional additional tests
# Inputs  original PCG64 generator, seed 1, 300 trials
# Outputs  39_trans/tables/adjustment_trials.tsv
# Working directory  research/R. Rscript 39_trans/section_39q2b_rank_checks.R

source("39_trans/maps.R")
source("39_trans/significance.R")
source("39_trans/significance_ranks.R")
numpy <- reticulate::import("numpy",convert=FALSE)
generator <- numpy$random$default_rng(1L)
single <- function(x) as.numeric(reticulate::py_to_r(x))

# 39q2b.1  Preserve the order, including the unused branch at p = 1 ------
# These draws reproduce the verification program. The trials do not
# estimate uncertainty in any biological observation.
checks <- vector("list",300L)
for (t in 0:299) {
    n <- as.integer(single(generator$integers(5L,400L)))
    clip <- array_from_file(generator$random(n)) < .3
    p <- 10^(-array_from_file(generator$uniform(0,9,n)))
    p[clip] <- 1
    tie <- array_from_file(generator$random(n)) < .2
    p[tie] <- p[1L]
    extra <- numeric()
    if (t %% 2L==0L) {
        add <- as.integer(single(generator$integers(1L,100L)))
        extra <- 10^(-array_from_file(generator$uniform(0,9,add)))
    }
    tests <- n*single(generator$uniform(1,5))
    shift <- if (t%%3L) as.integer(single(generator$integers(0L,50L))) else 0L
    checked <- rank_trial(p,tests,extra,shift)
    checks[[t+1L]] <- cbind(data.table(trial=t,ties=sum(duplicated(p))),checked)
}
results <- rbindlist(checks)
print(head(results))
print(results[,.(trials=.N,failed=sum(changed>0L))])
write_precise(results,file.path(out,"adjustment_trials.tsv"))
stopifnot(all(results$changed==0L))
cat("Saved all ranking comparisons in",out,"\n")
