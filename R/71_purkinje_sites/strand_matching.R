# 71_purkinje_sites/strand_matching.R
# The matched-track and raw-read analyses share zero-based dyad keys.
# Never interpolate an absent strand. A tiny negative produced by the
# original track fit is truncated to zero only on this matched route.
source("70_purkinje/strand_profiles.R")
pc_support <- function(chr) readRDS(file.path("71_purkinje_sites/sites",paste0(chr,".rds")))
pc_dna <- function(chr) {
  profiles <- pc_grid(chr)
  values <- profiles$raw
  low <- which(values<0)
  if (length(low) && min(values[low])<= -1e-12) stop("Unexpected fraction on ",chr," at ",low[1])
  values[low] <- 0
  list(pos=profiles$pos,raw=values)
}

# A strand qualifies only if present at every requested stage. M
# and H share coordinates by construction. Keep each strand flag.
strand_intersection <- function(values,stages) {
  good <- is.finite(values[,,stages[1],"m"])
  for (stage in stages[-1]) good <- good & is.finite(values[,,stage,"m"])
  good
}

# For each dyad, average the available matched strands first. A
# cytosine present on just one strand still contributes one dyad.
# At the single precision addition step preserve the stored convention.
pc_dyad_means <- function(raw,flags,indices,stages=pc_stages) {
  both <- flags[indices, ,drop=FALSE]
  n <- rowSums(both)
  stopifnot(all(n>0L))
  values <- list()
  for (age in stages) for (mark in pc_marks) {
    x <- matrix(raw[indices,,age,mark],ncol=2L)
    x[!both] <- 0
    values[[paste(age,mark,sep="_")]] <- float32(x[,1]+x[,2])/n
  }
  result <- do.call(cbind,values)
  stopifnot(all(is.finite(result)))
  result
}

# Lab rows already represent dyads. Preserve the 0–15 pool
# numbering and interleave M and H within each library.
lab_dyad_means <- function(site,indices) {
  stopifnot(all(site$common[indices]))
  data <- aperm(site$milli[indices,,,drop=FALSE],c(1,3,2))
  dim(data) <- c(length(indices),32L)
  colnames(data) <- paste0("lib",rep(0:15,each=2L),"_",pc_marks)
  float32(data/1000)
}
