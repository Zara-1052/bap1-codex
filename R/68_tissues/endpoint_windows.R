# 68_tissues/endpoint_windows.R
# A window's weight changes when balancing its endpoint. Its
# within-window projection remains fixed once we have identified
# the sites shared by the two assays and the Li control series.
source("68_tissues/paired_tissues.R")
source("68_pairs/call_background.R")
endpoint_arms <- c("stable","gain","loss")
endpoint_responses <- c("ACE_H","nanopore_H","CBM2_H","CBM3_H","nanopore_T")
endpoint_features <- c("A","B","TM","D1","gc","extra_cg")
endpoint_states <- c("s_early","s_late","h_early","h_late")

# Aggregate the two comparisons separately. A matrix for each
# predictor contains all six predictor cross-products followed
# by five cross-products with the measured outcomes.
within_tiles <- function(d,i,ace,profile) {
  g <- d$region[i]
  mouse <- mouse_counts(d$raw[i,,,,drop=FALSE])
  depth <- mouse[,,,1]+mouse[,,,2]+mouse[,,,3]
  h <- mouse[,,,1]/depth
  t <- (mouse[,,,1]+mouse[,,,2])/depth
  side <- function(j) {
    matrix <- cbind(ace[i,j,1]/ace[i,j,2],(h[,1,j]+h[,2,j])/2,
                  h[,1,j],h[,2,j],(t[,1,j]+t[,2,j])/2)
    colnames(matrix) <- endpoint_responses
    100*matrix
  }
  plus <- side(1L)
  minus <- side(2L)
  comparisons <- list(dyad=(plus+minus)/2,strand=plus-minus)
  entries <- list()
  for (kind in names(comparisons)) {
    target <- comparisons[[kind]]
    x <- sequence_matrix(profile,d$words[i],kind)[,endpoint_features]
    fit <- local_design(x,g,kind)
    joint <- cbind(x,target)
    blocks <- lapply(endpoint_features,function(term)
       rowsum(fit$wx[,term]*joint,fit$id,reorder=FALSE))
    gram <- do.call(cbind,blocks)
    check <- matrix(colSums(gram),nrow=6L,byrow=TRUE)
    stopifnot(max(abs(check[,1:6]-fit$xx))<1e-7,
         max(abs(check[,7:11]-crossprod(fit$wx,target)))<1e-7)
    means <- rowsum(target,fit$id,reorder=FALSE)/fit$n
    entries[[kind]] <- cbind(means,gram)
  }
  list(tile=unique(g),n=fit$n,values=do.call(cbind,entries))
}
# Assign a half-open band of width five percentage points. At
# 100 percent use the final interval. The outcome remains unrounded.
endpoint_bands <- function(states) {
  arms <- age_label(states[,"s_late"]-states[,"s_early"])
  members <- do.call(cbind,arms[endpoint_arms])
  stopifnot(max(rowSums(members))<=1L)
  band <- pmin(19L,floor(round(states[,"s_late"]/5,9)))
  arm <- max.col(members,ties.method="first")
  arm[rowSums(members)==0L] <- NA_integer_
  list(band=band,arm=arm,cell=20L*(arm-1L)+band+1L,members=members)
}
