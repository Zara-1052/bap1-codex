# 87_activity_history/age_effects.R
# A coefficient is always mutant minus control in log2 units.
# Collection intercepts allow each date its own baseline. The two
# genotypes need not be equally represented after a deletion.
history_design <- function(mut,date) {
  d <- sort(unique(date),method="radix")
  columns <- outer(as.character(date),as.character(d),"==")
  colnames(columns) <- as.character(d)
  cbind(mutant=as.numeric(mut),columns)
}
coefficient <- function(y,design,j=1L) {
  fit <- lm.fit(design,y)
  df <- length(y)-fit$rank
  stopifnot(df>0,fit$rank==ncol(design))
  variance <- sum(fit$residuals^2)/df
  se <- sqrt(variance*solve(crossprod(design))[j,j])
  c(delta=unname(fit$coefficients[j]),se=unname(se),df=df)
}
with_interval <- function(estimate) {
  half <- qt(.975,estimate["df"])*estimate["se"]
  data.frame(delta=estimate[1],se=estimate[2],df=estimate[3],
             lo=estimate[1]-half,hi=estimate[1]+half,row.names=NULL)
}

# Welch–Satterthwaite combination of independent estimates.
# Used once for mutant minus control, again for adult minus P12.
difference <- function(a,b) {
  v <- c(a["se"],b["se"])^2
  df <- sum(v)^2 / sum(v^2 / c(a["df"],b["df"]))
  c(delta=unname(a[1]-b[1]),se=sqrt(sum(v)),df=df)
}
age_effects <- function(values,samples,show_separation=FALSE) {
  stopifnot(nrow(samples)==length(values),all(is.finite(values)))
  mutant <- samples$gt=="mut"
  mean_se <- function(x) c(delta=mean(x),se=sd(x)/sqrt(length(x)),df=length(x)-1L)
  one_model <- function(adjust) {
    one_age <- function(label) {
      use <- samples$stage==label
      y <- values[use]
      m <- mutant[use]
      if (adjust=="collection") {
        design <- history_design(m,samples$collection[use])
        coefficient(y,design)
      } else difference(mean_se(y[m]),mean_se(y[!m]))
    }
    p12 <- one_age("P12")
    adult <- one_age("adult")
    estimates <- list(p12,adult,difference(adult,p12))
    data.frame(adjust,term=c("P12","adult","interaction"),
               do.call(rbind,lapply(estimates,with_interval)))
  }
  out <- rbind(one_model("collection"),one_model("unadjusted"))
  if (show_separation) {
    # All mutants above all controls gives a positive first margin.
    # All below gives a negative second margin.
    out$min_mut_minus_max_ctrl <- out$max_mut_minus_min_ctrl <- NA_real_
    for (stage in c("P12","adult")) {
      a <- values[samples$stage==stage & !mutant]
      b <- values[samples$stage==stage & mutant]
      out$min_mut_minus_max_ctrl[out$term==stage] <- min(b)-max(a)
      out$max_mut_minus_min_ctrl[out$term==stage] <- max(b)-min(a)
    }
  }
  out
}
# Pool only the residual variance across ages. No shared collection
# baseline is needed because acquisition dates are specific to age.
pooled_interaction <- function(y,samples) {
  mut <- samples$gt=="mut"
  design <- cbind(history_design(mut,samples$collection),
                  interaction=mut*(samples$stage=="adult"))
  with_interval(coefficient(y,design,ncol(design)))
}
