# 57_alternatives/section_57x03_hazard_approximation.R
# Can a proportional change in cumulative exposure explain the two measurements?
# Unit: one hypothetical modification probability and a fixed number of read draws.
# Inputs: draw counts 5, 8 and 12. This mathematical step precedes the assay test.
# Outputs: 57_alternatives/tables/hazard_coefficients.tsv and hazard_grid.tsv.gz.
# Working directory: research/R
# Rscript 57_alternatives/section_57x03_hazard_approximation.R

source("57_alternatives/finite_depth.R")
draws <- c(5L,8L,12L)
p <- seq(0,1,length.out=10001)
weight <- p*(1-p)^2
target <- -weight*log(pmax(1-p,1e-50))

# 1. A literal -log(1-p) diverges at p=1. Weighting by p(1-p)^2
# gives a function with finite endpoints. Here every point on a probability
# grid is a numerical check. The bound itself uses the Chebyshev tail.
first <- hazard_coefficients(8L)
print(first)
print(cbind(p,target)[c(1,5001,9901,10001),])

# 2. Recombine the d+1 possible count values under the binomial model.
# Both the target approximation and its error must shrink near zero.
coefficients <- grid <- list()
for (d in draws) {
  b <- hazard_coefficients(d)
  values <- vapply(0:d,function(k) dbinom(k,d,p),numeric(length(p)))
  estimate <- as.vector(values%*%b$weighted_hazard)
  margin <- as.vector(values%*%b$margin)
  discrepancy <- abs(as.vector(values%*%b$weight)-weight)
  stopifnot(max(discrepancy)<1e-12,max(abs(estimate-target)-margin)<2e-10)
  cat(d,"draws, maximum allowed log approximation error",max(margin),"times p\n")
  coefficients[[as.character(d)]] <- b
  grid[[as.character(d)]] <- data.frame(d,p,weight,target,estimate,margin)
}
write_precise(do.call(rbind,coefficients),file.path(review_folder,"hazard_coefficients.tsv"))
write_precise(do.call(rbind,grid),file.path(review_folder,"hazard_grid.tsv.gz"))
cat("Saved the three error envelopes in",review_folder,"\n")
