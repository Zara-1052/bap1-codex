# 90_genotype/pool_scenarios.R
# Relative Bap1 depth under equal DNA input from three animals. Rho is
# recombined tissue retention in the corresponding assay and stage.
retention_scenarios <- function(rho) {
    c(intact=1,
      ctrl_pool_one_het_cre=1-(1-rho)/6,
      ctrl_pool_one_flfl_cre=(2+rho)/3,
      mut_pool_one_intact=(2*rho+1)/3,
      mut_pool_one_het_cre=(2*rho+(1+rho)/2)/3,
      single_het_cre=(1+rho)/2,
      recombined=rho)
}
# The first evoC and Hi-C releases omitted the one-heterozygote mutant
# pool. The final common function tested this seventh possibility too.
scenario_set <- function(retention,se_log,rho,keep=TRUE,initial=FALSE) {
    expected <- retention_scenarios(rho)
    if (initial) expected <- expected[names(expected)!="mut_pool_one_het_cre"]
    compatible <- abs(log(retention/expected))<=1.96*se_log
    paste(names(expected)[compatible==keep],collapse=";")
}
# Historical release tables communicated intermediate values in rounded
# text. Use this function only when tracing a downstream calculation
# that read such a table. Keep continuous estimates separately.
reported <- function(x,digits=4L) {
    values <- as.numeric(x)
    observed <- !is.na(values)
    values[observed] <- as.numeric(sprintf(paste0("%.",digits,"g"),values[observed]))
    values
}
