# 29_sides/section_29s02_choose_a_side.R
# Which flank has the stronger H3K36me2 response, and does an independent pair confirm it?
# Unit    one complete summit, distance band, selector and disjoint allocation of replicates
# Inputs  29s01 paired measurements and H3K36me2 panels, 29i04 laboratory and developmental signals
# Outputs 29_sides/tables/ side_assignments.rds, side_support.tsv.gz and side_weights.tsv.gz
# From research/R in mariner_env run
# Rscript 29_sides/section_29s02_choose_a_side.R

library(data.table)
setDTthreads(1L)
source("29_sides/side_selection.R")
d <- side_sites()
k36 <- side_k36()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s02.1  Inspect the first balanced split in the 11–50 kb band ----
# Pick one male and one female pair. Their mutant-minus-control
# response is compared right minus left. A second pair of each sex
# supplies the control asymmetry used for balance, the last two
# pairs test whether the nominated side also gains in new animals.
rotation <- k36_roles()[[1L]]
example <- k36_splits(k36$outer)[[1L]]
print(rotation)
pick <- nominate_flanks(d,"k36me2","outer","local",.25,example)
print(pick$audit)
chosen <- pick$pick$index
print(head(data.table(landmark=d$landmark[chosen],score=example$score[chosen],
     nominated=ifelse(pick$pick$right,"right","left"),
     validation=example$verify[chosen],weight=pick$pick$weight/2)))

# 29s02.2  Compare the top quarter with all nonzero scores ----
# At each distance the local model balances H2AK119ub, H3K27ac,
# control accessibility and base composition. The extended model
# adds early marks and the P21 minus P7 input. For normal development
# use alternate groups of input units as selection and validation.
plans <- list()
for (band in bands) for (driver in side_drivers) {
  models <- if (driver=="k36me2") c("unadjusted","local","extended") else c("unadjusted","local")
  fractions <- if (driver=="k36me2") c(.25,1) else .25
  for (model in models) for (fraction in fractions)
    plans[[length(plans)+1L]] <- list(band=band,driver=driver,model=model,fraction=fraction)
}
choose_sides <- function(plan) {
  band <- plan$band
  driver <- plan$driver
  splits <- if (driver=="k36me2") k36_splits(k36[[band]]) else developmental_splits(d,band,driver)
  side_comparison(d,driver,band,plan$model,plan$fraction,splits)
}
fits <- parallel::mclapply(plans,choose_sides,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("Plan ",bad[1L]," ",fits[[bad[1L]]])

# 29s02.3  Average each site's left and right mass over supported splits ----
# Right-mass minus left-mass signs a right-minus-left measurement.
# The pooled masses can agree even at a site chosen in every split.
combined <- save_orientations(fits,"side")
audit <- combined$support
print(audit[frac==.25 & model=="local",.(attempts=.N,fits=sum(supported),
              chosen=mean(score),validation=mean(holdout)),by=.(region,driver)])

