# 29_ub_dependence/site_definitions.R
# Keep the primary call, activity and quantitative sensitivity
# populations separate even when they share a set of summits.
source("29_sides/flank_panels.R")
source("27_esc/window_features.R")
source("29_polycomb/cross_design.R")
exposure_root <- "29_ub_dependence/tables"
labels <- c(primary="ub",external="ub",acetyl="ac",access="atac",amount="ub",flat="ac")
four <- c("lowU_lowK","lowU_highK","highU_lowK","highU_highK")
shared <- c("ub_c","ac_c","atac_c","n_ub_c","n_ac_c","gc","lnref","hidden","lntss","protein_body",
            "cgi","baseline")
acetylation <- c("ac_d","n_ac_d")
within_ub <- c("ub_d","n_ub_d")
within_k36 <- c("score","score_squared")
# Only compare heights from the same source row and summit.
profile <- function(x,assay,area,tracks) {
  data <- as.data.table(read_panel(assay,area))
  i <- match(x$row,data$row)
  stopifnot(!anyNA(i),!anyDuplicated(i),identical(x$chrom,data$chrom[i]),all(x$center==data$center[i]))
  as.matrix(data[i,tracks,with=FALSE])
}
six_pairs <- function(x,assay,area,tracks) {
  y <- historical_log(1+profile(x,assay,area,tracks))
  stopifnot(ncol(y)==12L)
  aperm(array(y,c(nrow(y),6L,2L)),c(1L,3L,2L))
}
# Splits are one male and one female in each of the three
# non-overlapping roles. 'all' uses the average across both
# genotypes as the K36 covariate and has no held validation.
all_pairs <- list(selected=1:6,control=NULL,checked=NULL)
numbers <- function(x)if(is.null(x)) NA_character_ else paste(x,collapse=",")
nominate_k36 <- function(d,m,plan) {
  y <- copy(d)
  s <- plan$selected
  score <- rowMeans(m[,2L,s]-m[,1L,s])
  y[,score:=score]
  y[,score_squared:=score^2]
  if (is.null(plan$control)) {
    y[,baseline:=rowMeans(matrix(m,nrow(m)))]
    y[,validation:=NA_real_]
  } else {
    y[,baseline:=rowMeans(m[,1L,plan$control])]
    y[,validation:=rowMeans(m[,2L,plan$checked]-m[,1L,plan$checked])]
  }
  bounds <- as.numeric(quantile(score,c(.25,.75)))
  stopifnot(bounds[2L]>bounds[1L])
  i <- which(score<=bounds[1L] | score>=bounds[2L])
  x <- y[i]
  group <- 2L*as.integer(x$positive)+as.integer(x$score>=bounds[2L])
  stopifnot(setequal(group,0:3))
  list(data=x,positions=i,group=group,lo=bounds[1L],hi=bounds[2L])
}
