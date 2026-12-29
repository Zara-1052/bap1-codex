# 29_k36_context/context_design.R
# Keep the four roles in the same order for weights and
# outcomes. 'Above' is a strict median cut, optionally on
# both independent marks. 'Higher' is the upper quarter of
# the measured K36 genotype difference in the selecting pair.
source("29_ub_dependence/site_definitions.R")
source("29_coding/block_measurements.R")
context_root <- "29_k36_context/tables"
context_arms <- c("rest_lowerK","rest_higherK","above_lowerK","above_higherK")
match_all <- c("ub_c","ub_d","ac_c","ac_d","n_ub_c","n_ub_d","n_ac_c","n_ac_d",
     "atac_c","protein_body","cgi","gc","lnref","lntss","hidden",
     "initial_rna","window_ctrl","baseline")
match_reference <- c("P21_k36","P21_k27","P21_k36_sq","P21_k27_sq")
match_dose <- c("score","score_squared")
features <- c(match_all,match_reference,match_dose,"validation")
context_panel <- function(d,ref,metric,grouping) {
  x <- copy(d)
  a <- ref[[paste0("P21_H3K36me2_",metric)]]
  b <- ref[[paste0("P21_H3K27me3_",metric)]]
  above36 <- a>median(a)
  above27 <- b>median(b)
  x[,positive:=switch(grouping,joint=above36 & above27,k36=above36,k27=above27)]
  x[,P21_k36:=(rank(a,ties.method="average")-.5)/.N]
  x[,P21_k27:=(rank(b,ties.method="average")-.5)/.N]
  x[,P21_k36_sq:=P21_k36^2]
  x[,P21_k27_sq:=P21_k27^2]
  x
}
# Match the public marks across K36 levels within context.
# Match K36 change across contexts within K36 level.
context_fit <- function(x,group,method) {
  if (method=="raw") return(balance(x,group,min_ess=40))
  fit <- balance(x,group,match_all,match_reference,match_dose,min_ess=40)
  observed <- crossprod(fit$weights,as.matrix(x[,..features]))
  for (j in 2:4) stopifnot(max(abs(observed[1,match_all]-observed[j,match_all]))<1e-7)
  for (j in c(1,3)) stopifnot(max(abs(observed[j,match_reference]-observed[j+1,match_reference]))<1e-7)
  for (j in c(1,2)) stopifnot(max(abs(observed[j,match_dose]-observed[j+2,match_dose]))<1e-7)
  fit
}
