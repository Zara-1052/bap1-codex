# 56_pilot/pilot_moments.R
# A regression and a direct preference comparison can use different
# CpGs. Retain the eligibility rule and the selected indices with
# their measurement totals, including small and empty strata.
source("56_pilot/pilot_assays.R")
pilot_products <- "56_pilot/products"
pilot_summary_fields <- c("n","higher","lower","tied","plus",pilot_endpoints)

# Profile the same position in the two normal ages. Both mice at
# each age must have both sides for use as a strand reference.
normal_reference <- function(data) {
  counts <- data$external
  rate <- 100*counts[,,,"m"]/counts[,,,"n"]
  young <- (rate[,1,]+rate[,2,])/2
  old <- (rate[,3,]+rate[,4,])/2
  known <- data$sites$known
  stopifnot(all(is.finite(young[known,])),all(is.finite(old[known,])))
  list(young=young,old=old,known=known)
}
pilot_response <- function(data,j,reference) {
  n <- data$pilot[,j,,"n"]
  value <- 100*data$pilot[,j,,"m"]/n
  batch <- pilot_batch[j]
  ctrl <- data$control[,3L-batch]
  mut <- data$mutant[,3L-batch]
  reference_mean <- if (j<=2L) ctrl else mut
  estimate <- single_strand(value,n,reference_mean)
  raw <- single_strand(value,n,rep(50,nrow(n)))
  young <- reference$young
  old <- reference$old
  known <- reference$known
  with_young <- single_strand(value,n,ifelse(known,rowMeans(young),0))
  with_old <- single_strand(value,n,ifelse(known,rowMeans(old),0))
  measured <- rowSums(n>0)
  both <- measured==2L
  other <- pilot_pairs[[batch]]
  peer <- other[other!=j]
  stopifnot(length(peer)==1L,pilot_batch[peer]==batch,(peer<=2)!=(j<=2))
  shared <- both & rowSums(data$pilot[,peer,,"n"]>0)==2L
  tests <- list(both_strands=both,paired_normal=both & known,
       single_adjusted=measured>0 & known,exactly_one=measured==1L & known,
       has_common_pair=shared,one_each=n[,1]==1L & n[,2]==1L)
  reference7 <- young[,1]-young[,2]
  reference79 <- old[,1]-old[,2]
  observation <- cbind(pilot=estimate,reference7,reference79,pilot_7=estimate-reference7,
       pilot_79=estimate-reference79,control_T=ctrl,mutant_T=mut,pilot_T=rowMeans(value,na.rm=TRUE),
       depth=rowMeans(n),depth_diff=n[,1]-n[,2],both,single_raw=raw,single_adj7=with_young,
       single_adj79=with_old,shifted_coverage=as.numeric(n[,1]>0)-as.numeric(n[,2]>0))
  stopifnot(identical(colnames(observation),pilot_endpoints))
  list(response=observation,eligible=tests)
}

# Screens for normal gains, losses and stable windows use the opposite
# adult batch. The other groups, including P20 fifths, have no age screen.
pilot_rows <- function(data,j,mode,group,screen,eligibility,full_end=FALSE) {
  name <- paste0(group,screen)
  if (group %in% pilot_groups) stopifnot(substr(screen,2,2)!=pilot_batch[j])
  mask <- if (full_end) data$full_end[[name]] else data$masks[[name]]
  stopifnot(length(mask)>0L,length(eligibility[[mode]])==nrow(data$sites))
  which(eligibility[[mode]] & mask[data$sites$region])
}
# X'X, X'Y and six sets of direct sums. Only signed endpoints change
# direction. A raw mean or count is invariant to exchanging the strands.
pilot_contributions <- function(x,y,rules,i) {
  predictors <- x[i,,drop=FALSE]
  outcomes <- y[i,,drop=FALSE]
  stopifnot(all(is.finite(outcomes)),all(is.finite(predictors)))
  gram <- crossprod(predictors,cbind(predictors,outcomes))
  signed <- c("pilot","reference7","reference79","pilot_7","pilot_79","depth_diff",
              "single_raw","single_adj7","single_adj79","shifted_coverage")
  totals <- t(vapply(pilot_signals,function(name) {
    rule <- rules[[name]]
    keep <- rule$keep[i]
    sign <- rule$sign[i[keep]]
    z <- outcomes[keep,,drop=FALSE]
    z[,signed] <- z[,signed,drop=FALSE]*sign
    c(n=nrow(z),higher=sum(z[,"pilot"]>1e-8),lower=sum(z[,"pilot"]< -1e-8),
      tied=sum(abs(z[,"pilot"])<=1e-8),plus=sum(sign>0),colSums(z))
  },numeric(length(pilot_summary_fields))))
  stopifnot(gram[1,1]==length(i),totals["all","n"]==length(i),
            all(rowSums(totals[,2:4])==totals[,1]))
  list(matrix=gram,signed=totals)
}
