# 45_acquisition/matching_age.R
# Common assignments and weighting for trajectory balance and calibration.
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/measurements.R")
arm_names <- c("gain","loss","stable")
balance_fields <- c("screen_early","screen_adult","screen","abs_screen","midpoint","screen_hmc",
  "early_hmc","n","nref","gc","visible","hmc_adult_ctrl","hmc_adult_mut","hmc_normal","hmc_mut_age",
  "hmc_adult","hmc_interaction","mc_adult","mc_interaction","total_P12_ctrl","total_adult_ctrl",
  "total_adult_mut","total_P12","total_adult","total_normal","total_mut_age","total_interaction",
  pair_fields,"adult_down5","adult_up5","ring_gain","ub_gain","atac_gain","atac_loss","ring_tested","ub_tested")

# These sets predate the extra requirement for a clean 4 kb neighborhood.
primary_500 <- function(chr) {
  x <- read_500(chr)
  x[x$clean & x$n>=5L, ]
}
discovery_shift <- function(x,e,a,pools) {
  pair <- age_roles(e,a,pools)$screen
  y <- as.matrix(x[paste0("total",pair-1L)])
  (y[,3]+y[,4])/2 - (y[,1]+y[,2])/2
}
# Only control columns enter screening variables. Reproduce the two float32
# means of the historical hmc table before binning at a fixed cutoff.
age_variables <- function(x,e,a,pools) {
  idx <- age_roles(e,a,pools)$screen
  z <- trajectory_values(x,e,a,pools)
  h <- as.matrix(x[paste0("hmc",idx-1L)])
  z$screen_hmc <- float32((h[,3]+h[,4])/2)
  z$early_hmc <- float32((h[,1]+h[,2])/2)
  z$midpoint <- (z$screen_early+z$screen_adult)/2
  z$abs_screen <- abs(z$screen)
  for (field in setdiff(balance_fields,names(z))) z[[field]] <- x[[field]]
  z$CG <- findInterval(x$n,c(6,8,10,15,25,50))
  z$GC <- x$gc %/% 40L
  z$mask <- findInterval(x$visible,c(250,400,500))
  z
}

# Each stratum gets its smallest arm count as target mass. An empty arm
# removes the whole stratum. Within each arm divide that mass equally
# among all its observations. Recompute the mass on each omission.
overlap_mass <- function(arm,stratum,chromosome,omit=0L) {
  k <- max(arm)
  use <- chromosome!=omit
  index <- (stratum-1L)*k+arm
  counts <- matrix(tabulate(index[use],nbins=k*max(stratum)),nrow=k)
  mass <- pmin(counts[1, ],counts[2, ])
  if (k==3L) mass <- pmin(mass,counts[3, ])
  total <- sum(mass)
  if (!total) stop("No strata with all arms for omission ",omit)
  weight <- mass[stratum] / pmax(1L,counts[index]) * use / total
  list(weight=weight,mass=mass,total=total)
}
weighted_arms <- function(data,arm,stratum,chromosome) {
  data <- as.matrix(data)
  stopifnot(all(is.finite(data)),all(chromosome %in% 1:19),all(arm %in% 1:3))
  arms <- arm_names[seq_len(max(arm))]
  indices <- split(seq_along(arm),arm)
  estimates <- setNames(lapply(arms,function(name)
    matrix(NA_real_,20L,ncol(data),dimnames=list(c("none",autosomes),colnames(data)))),arms)
  support <- list()
  # An observation in a stratum lacking a group can never gain support
  # by deleting a chromosome. Avoid storing its contribution repeatedly.
  full <- overlap_mass(arm,stratum,chromosome)
  observed <- which(full$weight>0)
  arm <- arm[observed]
  stratum <- stratum[observed]
  chromosome <- chromosome[observed]
  data <- data[observed,,drop=FALSE]
  rows <- split(seq_along(arm),arm)
  for (drop in 0:19) {
    result <- overlap_mass(arm,stratum,chromosome,drop)
    for (j in seq_along(arms)) {
      i <- rows[[j]]
      w <- result$weight[i]
      stopifnot(abs(sum(w)-1)<1e-9)
      if (drop<=1) {
        by_stratum <- rowsum(w,stratum[i])
        stopifnot(max(abs(by_stratum-result$mass[as.integer(rownames(by_stratum))]/result$total))<1e-8)
      }
      estimates[[j]][drop+1L, ] <- as.vector(crossprod(w,data[i,,drop=FALSE]))
      if (drop==0) {
        support[[j]] <- data.frame(arm=arms[j],matched=sum(w>0),before=length(indices[[j]]),
           mass=result$total,strata=sum(result$mass>0),ess=1/sum(w^2),max_weight=max(w))
      }
    }
  }
  list(means=estimates,support=do.call(rbind,support),weights=full$weight)
}
