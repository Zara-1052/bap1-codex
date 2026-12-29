# 89_kinetics/compare_composition.R
source("89_kinetics/two_steps.R")

# Four rows describe one assignment or an equal-weight average over them.
# A positive error is a measured value above the trajectory prediction.
# The adult mutant total sets the stopping time. Its composition is held
# out of the control fit and supplies the prediction errors.
compare_paths <- function(x,path,integrate=FALSE) {
  if (min(x)<=0 || max(x)>=100) return(list(status="boundary or outside simplex"))
  start <- x["P12_ctrl", ]
  mutant <- x["P12_mut", ]
  end <- x["adult_ctrl", ]
  adult <- x["adult_mut", ]
  T <- 100-x[,"U"]
  H <- x[,"H"]
  q <- H/T
  adult_total <- T[[4]]-T[[3]]
  amount <- adult_total*(q[[4]]+q[[3]])/2
  share <- (q[[4]]-q[[3]])*(T[[4]]+T[[3]])/2
  adult_H <- H[[4]]-H[[3]]
  stopifnot(abs(adult_H-amount-share)<1e-7)
  changes <- list(share_start=100*q[[1]],share_final=100*q[[3]],
    mut_share_start=100*q[[2]],mut_share_final=100*q[[4]],
    amount_h=amount,composition_h=share,adult_H=adult_H,adult_M=adult[["M"]]-end[["M"]],
    adult_total=adult_total,early_H=H[[2]]-H[[1]],early_M=mutant[["M"]]-start[["M"]])

  total_normal <- T[[3]]-T[[1]]
  total_mutant <- T[[4]]-T[[2]]
  if (abs(total_normal)<.05) return(c(list(status="no sizeable control span"),changes))
  fraction <- total_mutant/total_normal
  linear_h <- H[[2]]+fraction*(H[[3]]-H[[1]])
  share_h <- (q[[2]]+fraction*(q[[3]]-q[[1]]))*T[[4]]
  model <- fit_steps(start,end,path)
  result <- c(list(status=model$status,progress_linear=fraction,h_linear=linear_h,h_share=share_h,
    h_obs=H[[4]],h_resid_linear=H[[4]]-linear_h,h_resid_share=H[[4]]-share_h,
    total_obs=T[[4]],total_start=T[[2]],total_normal=total_normal,total_mutant=total_mutant,
    h_normal=H[[3]]-H[[1]],h_mutant=H[[4]]-H[[2]],h_control=H[[3]],m_control=end[["M"]],
    m_obs=adult[["M"]],h_initial=H[[2]]),changes)
  if (model$status!="fitted") return(result)

  # Keep all diagnostic predictions even when this particular adult
  # total is unreachable. These test a fixed 74% and a full interval.
  result$first <- model$first
  result$second <- model$second
  progress <- time_for_total(model,mutant,T[[4]])
  result$progress <- progress
  if (is.finite(progress)) {
    predicted <- predict_steps(model,mutant,progress)[1, ]
    stopifnot(abs(predicted[["M"]]+predicted[["H"]]-T[[4]])<1e-7)
    result$h_pred <- predicted[["H"]]
    result$h_error <- H[[4]]-result$h_pred
    result$m_pred <- predicted[["M"]]
    result$m_error <- adult[["M"]]-result$m_pred
    result$within <- progress<=1
  } else {
    result$status <- "mutant total unreached"
  }
  if (path=="loss") {
    times <- (0:1000)/1000
    grid_h <- predict_steps(model,mutant,times)[,"H"]
    peak <- which.max(grid_h)
    result$h_max01 <- grid_h[peak]
    result$peak_time <- times[peak]
  }
  for (fraction in c(.74,1)) {
    predicted <- predict_steps(model,mutant,fraction)[1, ]
    prefix <- if (fraction==.74) "at74_" else "at100_"
    values <- list(h=predicted[["H"]],m=predicted[["M"]],sum=100-predicted[["U"]],
                   sum_err=predicted[["U"]]-adult[["U"]],h_err=H[[4]]-predicted[["H"]])
    result[paste0(prefix,names(values))] <- values
  }
  if (integrate) {
    matrix <- generator(path,model$first,model$second)
    for (time in c(progress[is.finite(progress)],.74,1)) {
      prediction <- predict_steps(model,mutant,time)[1, ]
      independent <- integrate_states(matrix,mutant,time)
      if (any(abs(independent-prediction)>2e-8+1e-8*abs(prediction))) {
        print(list(input=x,path=path,fit=model,t=time))
        stop("Failed composition check")
      }
    }
  }
  result
}
