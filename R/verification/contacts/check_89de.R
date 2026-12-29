# Rscript verification/contacts/check_89de.R from research/R
# The note shows rounded estimates. Compare at exactly those printed
# places. Allow 1e-8 for refitted predictions given the 1e-11 root
# tolerance and input rounding in the original. For the synthetic
# near-degenerate case, require the original rates and mass error.
source("verification/contacts/compare.R")
tables <- "89_kinetics/tables"
historical <- "89_kinetics/historical"
native <- "verification/contacts/iterations/89/first"
input <- function(path,name) fread(file.path(path,name))
check <- list()

# 1. The initial note followed the 45d panel without the 4 kb screen.
early <- input(historical,"initial_data.tsv")
proposal <- input(historical,"initial_example.tsv")
published <- readLines("../investigations/kinetics/predictions.md")
line <- published[startsWith(published,"**Prior evidence")]
reported <- regmatches(line,gregexpr("[0-9]+[.][0-9]+",line))[[1]]
units <- c("M_control_P12","M_control_adult","first","H_control_P12","H_control_adult",
           "second","T_mutant_adult","predicted_H","observed_H")
values <- c(early$M[c(1,3)],proposal$first,early$H[c(1,3)],proposal$second,
            early$T[4],proposal$predicted_H,proposal$observed_H)
digits <- nchar(sub("^.*[.]","",reported))
display <- mapply(function(y,d) sprintf("%.*f",d,y),values,digits)
claims <- data.frame(field=units,values,reported,display,agree=reported==display)
write_precise(claims,"verification/contacts/89d_proposal.tsv")
check$note <- check_columns(data.frame(units,display),data.frame(units,display=reported),"first note","units")
primary <- input("../investigations/acquisition/results","shortfall.tsv")
primary <- primary[panel=="primary" & unit=="tiles" & group=="loss20"]
for (measure in c("total","mc","hmc")) {
  field <- switch(measure,total="total",mc="M",hmc="H")
  keys <- paste(measure,early$stage,sep="_")
  check[[measure]] <- check_columns(data.frame(term=keys,y=early[[field]]),
    data.frame(term=keys,y=primary$value[match(keys,primary$measure)]),
    paste("initial",measure),"term",tolerance=1e-9,relative=6e-10)
}

# 2. All three comparisons use the same stopping total.
ref <- input(native,"comparison.tsv.gz")[direction=="loss" & selection=="at_least_20" & version=="raw"]
example <- input(tables,"loss_example.tsv")
parts <- input(tables,"loss_components.tsv")
truth <- data.table(selection="at_least_20",method=c("straight","share","two steps"),
  first=ref$first,second=ref$second,time=c(ref$progress_linear,ref$progress_linear,ref$progress),
  typed_total=ref$total_obs,observed_H=ref$h_obs,predicted_H=c(ref$h_linear,ref$h_share,ref$h_pred),
  error_points=c(ref$h_resid_linear,ref$h_resid_share,ref$h_error))
check$example <- check_columns(example,truth,"stopping total example","method",tolerance=1e-8)
components <- ref[,.(control_T=m_control+h_control,mutant_T=total_obs,control_q=share_final/100,
  mutant_q=mut_share_final/100,amount=amount_h,composition_change=composition_h,adult_H)]
check$parts <- check_columns(parts,components,"decomposition",tolerance=1e-8)
difference <- data.frame(quantity=c("minimum_windows","maximum_windows","rate_a","rate_b",
                "progress","observed","predicted","error"),
  first=c(proposal$n_min,proposal$n_max,proposal$first,proposal$second,
          proposal$progress,proposal$observed_H,proposal$predicted_H,proposal$error_points),
  final=c(ref$n_min,ref$n_max,ref$first,ref$second,ref$progress,ref$h_obs,ref$h_pred,ref$h_error))
difference$change <- difference$final-difference$first
write_precise(difference,"verification/contacts/89d_neighborhood.tsv")

# 3. Simulation inputs and closed-form solutions. exp() on the same random
# rate can differ by one unit in the final place across math libraries.
random <- input(tables,"simulated_rates.tsv")
grid <- input(tables,"known_rates.tsv")
sim <- input(native,"draws.tsv")
for (x in list(grid,random,sim)) setnames(x,c("a","b"),c("first","second"))
check$draws <- check_columns(random,sim,"NumPy draws",c("kind","case"),
  fields=c("U","M","H","t"))
check$rates <- check_columns(random,sim,"transformed rates",c("kind","case"),
  fields=c("first","second"),relative=2e-15)
check$closed <- check_columns(random,sim,"generated states",c("kind","case"),
  fields=c("U_end","M_end","H_end"),tolerance=1e-11)
stopifnot(nrow(grid)==72,nrow(random)==240,all(grid$integration_error<2e-8),
          all(random$integration_error<2e-8))
checks <- rbindlist(list(grid,random),fill=TRUE)
check$fit <- check_columns(checks[,.(first=a_fitted,second=b_fitted)],checks[,.(first,second)],
                           "recover 312 rate pairs",tolerance=1e-8,relative=1e-7)
check$times <- check_columns(checks[is.finite(time_recovered),.(t=time_recovered)],
  checks[is.finite(time_recovered),.(t)],"invert typed sum",tolerance=2e-6)

# 4. Compare against the actual SciPy log. Its interaction with nearly
# equal fitted rates was confined to the test. Numerical integration in
# the R section is independent of the DOP853 used in that log.
archived <- readLines("../logs/kinetics_validation.log")
lines <- grep("^(gain|loss) rates",archived,value=TRUE)
logged <- rbindlist(lapply(strsplit(lines," "),function(x) {
  data.table(path=x[1],a=as.numeric(sub("np.float64\\((.*)\\)","\\1",x[3])),b=as.numeric(x[4]),
    triangular_sum=as.numeric(x[7]),permuted_sum=as.numeric(x[10]),maximum_error=as.numeric(x[14]))
}))
test <- input(historical,"triangular.tsv")
for (x in list(test,logged)) setnames(x,c("a","b"),c("first","second"))
check$before <- check_columns(test,logged,"near-equal diagnostic","path",
                              tolerance=1e-13,exact=c("first","second"))
stopifnot(max(test$integrated_error)<1e-9,max(test$corrected_error)<1e-9,
          all(abs(test$triangular_sum-100)>1e-4))
write_comparisons(check,"89de.tsv")
