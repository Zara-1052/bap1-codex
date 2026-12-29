# 57_alternatives/recovery_products.R
# A change in recovery of just one read state affects both the
# measured proportion and depth. Avoid division by individual odds.
source("57_alternatives/pool_assignments.R")
recovery_terms <- function(p,a,b) {
  # First two columns are the reference genotype. The test-side
  # fraction g would equal s/(s+t) under fixed orientation odds.
  c <- p[,1]
  v <- p[,2]
  g <- p[,3]
  h <- p[,4]
  s <- c*(1-v)*h
  t <- (1-c)*v*(1-h)
  total <- s+t
  cbind(norm=b*total,increment=(a-b)*total,obs=b*(g*total-s),
        pred_altered_modified=(a-b)*(1-g)*total,pred_altered_unmodified= -(a-b)*g*total,
        mod_num=a*g*total,mod_den=b*s,unmod_num=a*(1-g)*total,unmod_den=b*t)
}
recovery_summary <- function(chrom,terms) {
  z <- em_sums(cbind(terms,norm_sq=terms[,"norm"]^2),chrom)
  stopifnot(min(z[,"mod_den"],z[,"unmod_den"])>0)
  means <- 100*z[,c("obs","pred_altered_modified","pred_altered_unmodified")]/z[,"norm"]
  modified <- means[,"pred_altered_modified"]
  unmodified <- means[,"pred_altered_unmodified"]
  shift <- 100*z[,"increment"]/z[,"norm"]
  stopifnot(max(abs(shift-modified+unmodified))<1e-9)
  cbind(means,residual_modified=means[,"obs"]-modified,residual_unmodified=means[,"obs"]-unmodified,
        required_mod_factor=z[,"mod_num"]/z[,"mod_den"],
        required_unmod_factor=z[,"unmod_num"]/z[,"unmod_den"],
        weighted_depth_shift=shift,effective_n=z[,"norm"]^2/z[,"norm_sq"])
}
