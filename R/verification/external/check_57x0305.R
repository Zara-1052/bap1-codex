# Rscript verification/external/check_57x0305.R
source("57_alternatives/finite_depth.R")
source("verification/external/em_review.R")
sets <- readRDS(file.path(em_tables,"finite_sites.rds"))
id <- dplyr::bind_rows(lapply(sets,"[[","id"))
keys <- c("group","orientation","draws","support")
observed <- lapply(sets,function(r) cbind(r$rows-1L,r$side<0))
# Converting between Chebyshev and power bases at degree 12 produces
# cancellation. The 2e-10 envelope criterion is also required in 57x03.
# 1e-11 on the count coefficients, 1e-9 on the resulting log ratios and
# percentage contrasts. Exact membership and signs.
checks <- list(review_members("links",id,keys,observed),
  em_test("hazard_coefficients","links",c("d","k"),1e-11))
checks <- c(checks,review_tests("links","hazard",keys),
      review_tests("links","bernstein",c(keys,"weighted","degree","threshold")))
# Recompute finite population probabilities by combinations, then
# integrate over the observed positive count at depth 20. For the
# weighted link use 4p(1-p) times the remaining d-2 draw probability.
p <- c(.01,.2,.3,.6,.75,.86,.95,.99)
obs <- 0:20
binomial <- function(rate) vapply(obs,function(j) dbinom(j,20,rate),numeric(length(rate)))
for (d in c(5L,8L,12L)) {
  pr <- subsample_counts(matrix(obs,ncol=1),matrix(20,21,1),d)[[1]]
  exact <- sapply(0:d,function(k) choose(obs,k)*choose(20-obs,d-k)/choose(20,d))
  stopifnot(max(abs(exact-pr))<1e-10)
  for (weighted in c(TRUE,FALSE)) {
    if (weighted) {
      k <- 1:(d-1)
      mass <- 4*choose(d-2L,k-1L)/choose(d,k)
      term <- sweep(pr[,k+1L],2,mass,"*")
    } else term <- pr
    degree <- ncol(term)-1L
    weight <- if (weighted) 4*p*(1-p) else rep(1,length(p))
    theory <- sapply(0:(degree-1L),function(j) weight*pbinom(j,degree,p,lower.tail=FALSE))
    above <- sapply(1:degree,function(k) rowSums(term[,(k+1L):(degree+1L),drop=FALSE]))
    stopifnot(max(abs(binomial(p)%*%above-theory))<1e-10,
              max(abs(binomial(p)%*%rowSums(term)-weight))<1e-10)
  }
  hazards <- rbind(c(.9,1.8,1.08,2.16),c(1,.3,2,.6))
  probabilities <- lapply(1:4,function(j) binomial(1-exp(-hazards[,j]))%*%pr)
  products <- hazard_products(probabilities,hazard_coefficients(d))
  stopifnot(all(products[,"pos_low"]<=products[,"neg_high"]),
            all(products[,"pos_high"]>=products[,"neg_low"]))
  cat(d,"draws, exact hypergeometric checks and both proportional exposure examples passed\n")
}
save_comparison(do.call(rbind,checks),"verification/external/57x0305.tsv")
