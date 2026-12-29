# 56_mixtures/profile_span.R
# Mean genotype effects and class contrasts for one comparison.
# An input row is a full estimate, a chromosome omission or one
# chromosome bootstrap. Positive genotype effects are mutant gains.
source("56_mixtures/group_amounts.R")
resampled_means <- function(by,draws) {
  totals <- draws%*%by
  if (any(totals[,1]<=0)) {
    print(head(draws[totals[,1]<=0,,drop=FALSE]))
    stop("No covered regions after resampling")
  }
  totals[,-1,drop=FALSE]/totals[,1]
}
mature_contrasts <- function(x,screen,roster) {
  roles <- pair_roles(screen,roster)
  s <- roles$screen
  index <- roles$test
  average <- function(i) rowMeans(x[,i,drop=FALSE])
  early <- x[,index[2,],drop=FALSE]-x[,index[1,],drop=FALSE]
  late <- x[,index[4,],drop=FALSE]-x[,index[3,],drop=FALSE]
  result <- cbind(screen_P12=average(s[1:2]),screen_adult=average(s[3:4]),
    young_control=average(index[1,]),young_mutant=average(index[2,]),
    adult_control=average(index[3,]),adult_mutant=average(index[4,]),
    young=rowMeans(early),young_F=early[,1],young_M=early[,2],
    adult=rowMeans(late),adult_F=late[,1],adult_M=late[,2])
  interaction <- result[,"adult"]-result[,"young"]
  control_age <- result[,"adult_control"]-result[,"young_control"]
  mutant_age <- result[,"adult_mutant"]-result[,"young_mutant"]
  stopifnot(max(abs(mutant_age-control_age-interaction))<1e-8)
  cbind(result,interaction,control_age,mutant_age,x[,-(1:16),drop=FALSE])
}
# The first 20 estimates describe the observed genome and individual
# omissions. Only the bootstrap draws determine the percentile interval.
chromosome_range <- function(x) {
  q <- quantile(x[-seq_len(20L)],c(.025,.975),names=FALSE,type=7)
  c(value=unname(x[1]),low=q[1],high=q[2],minimum_omit=min(x[2:20]),maximum_omit=max(x[2:20]))
}
observed_arms <- function(data,matrix,roster) {
  results <- labels <- list()
  tags <- data$sizes[1,mature_design]
  for (screen in age_screens) {
    get <- function(arm) resampled_means(data$sums[[paste(screen,arm)]],matrix)
    kr <- get(chromatin_arms[1])
    ac <- get(chromatin_arms[2])
    # A difference between arms requires the same chromosome weights.
    results[[screen]] <- mature_contrasts(kr-ac,screen,roster)
    levels <- mature_contrasts(rbind(kr[1,],ac[1,]),screen,roster)
    labels[[screen]] <- data.frame(tags[rep(1,2),],split=screen,arm=chromatin_arms,levels,row.names=NULL)
  }
  across <- Reduce("+",results)/length(results)
  least <- function(arm) min(data$sizes$retained[data$sizes$arm==arm])
  standard <- data.frame(tags,n_both=least(chromatin_arms[1]),n_ac=least(chromatin_arms[2]))
  intervals <- t(apply(across,2,chromosome_range))
  contrasts <- data.frame(standard[rep(1,nrow(intervals)),],measure=rownames(intervals),intervals,row.names=NULL)
  list(standard=standard,observed=dplyr::bind_rows(labels),differences=across,contrasts=contrasts)
}

# Under a common convex mixture, the arm difference in any genotype
# must fall between the smallest and largest class differences. The
# largest possible separation is their span. Recompute both extrema
# within each bootstrap, even if the extremal class switches.
class_excess <- function(estimates,reference,name) {
  y <- estimates$differences
  profiles <- y[,reference,drop=FALSE]
  top <- Reduce(pmax,as.data.frame(profiles))
  bottom <- Reduce(pmin,as.data.frame(profiles))
  span <- top-bottom
  target <- -y[,"adult"]
  tests <- cbind(range=span,observed_size=target,excess=target-span)
  report <- t(apply(tests,2,chromosome_range))
  data.frame(estimates$standard[rep(1,3),],evidence=name,quantity=rownames(report),report,
             hi_type=reference[which.max(profiles[1,])],lo_type=reference[which.min(profiles[1,])],row.names=NULL)
}
