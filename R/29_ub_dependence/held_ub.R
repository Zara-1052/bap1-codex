# 29_ub_dependence/held_ub.R
# Use half of the H2AK119ub preparations to choose the site
# population. Reserve the other half for a direct readout.
source("29_ub_dependence/exposure_fit.R")
ub_roles <- CJ(first=1:2,second=3:4,third=5:6)
ub_roles[,fold:=.I-1L]
ub_definitions <- data.table(method=c("raw","matched","narrow","pooled","split"),
     halfwidth=c(.05,.05,.025,.05,.05),pooled=c(FALSE,FALSE,FALSE,TRUE,FALSE))
assign_ub <- function(model,selected,held,pooled) {
  stopifnot(length(selected)==3L,length(held)==3L,identical(sort(c(selected,held)),1:6))
  reserved <- held
  d <- copy(model$d)
  for (region in c("local","near")) {
    prefix <- if (region=="local") "" else "n_"
    u <- model$u[[region]]
    baseline <- if (pooled) rowMeans(matrix(u[,,selected],nrow(d))) else rowMeans(u[,1L,selected])
    d[,(paste0(prefix,"ub_c")):=baseline]
    d[,(paste0(prefix,"ub_d")):=rowMeans(u[,2L,selected]-u[,1L,selected])]
    d[,(paste0(prefix,"checked")):=rowMeans(u[,2L,reserved]-u[,1L,reserved])]
    d[,(paste0(prefix,"check_c")):=rowMeans(u[,1L,reserved])]
  }
  d
}
# Return both means of logs and log ratios of native means
# for a held preparation. Log2(1 + height) was measured before
# calculating either quantity.
held_readout <- function(w,u,held,stamp) {
  records <- list()
  for (j in held) {
    a <- as.numeric(crossprod(w,u[,1L,j]))
    b <- as.numeric(crossprod(w,u[,2L,j]))
    first <- as.numeric(crossprod(w,expm1(log(2)*u[,1L,j])))
    second <- as.numeric(crossprod(w,expm1(log(2)*u[,2L,j])))
    stopifnot(min(first)>0,min(second)>0)
    records[[length(records)+1L]] <- cbind(stamp,held_pair=j,group=four,control_log=a,
         mutant_log=b,control=first,mutant=second,mean_log_difference=b-a,log_mean_ratio=log2(second/first))
  }
  rbindlist(records)
}
