# 57_alternatives/finite_depth.R
# Translate an analytic function of a modification probability into
# quantities computed from finite read counts. Keep the estimation
# step separate from the genotype comparison.
source("57_alternatives/pool_assignments.R")

# In the Chebyshev basis T_k the series for log(q) has known
# coefficients at x=2q-1. Multiply by -q², retaining degree d-1.
# T_i*T_j equals (T_(i+j) + T_|i-j|)/2. Terms beyond d+1 in the log
# series cannot contribute because q² has degree two.
log_envelope <- function(d) {
  j <- 1:(d+1L)
  logged <- c(-2*log(2),2*(-1)^(j-1)/j)
  negative_q2 <- -c(3/8,1/2,1/8)
  coeff <- numeric(d)
  for (i in 0:2) for (k in 0:(d+1L)) {
    for (index in c(i+k,abs(i-k))) if (index<d)
       coeff[index+1L] <- coeff[index+1L]+negative_q2[i+1L]*logged[k+1L]/2
  }
  # The omitted terms have alternating sign. At x=-1 they add with
  # the same sign and the exact limiting value is zero.
  k <- 3:(d-1L)
  expected <- 3/(k*(k^2-1)*(k^2-4))
  stopifnot(max(abs(coeff[k+1L]*(-1)^k-expected))<1e-12)
  epsilon <- abs(sum(coeff*(-1)^(0:(d-1L))))+1e-10
  list(coefficients=coeff,epsilon=epsilon)
}

# Degrees run down the rows. Build T_k(1-2p) using the standard
# recurrence, with q=1-p. Columns give the successive polynomials.
power_basis <- function(d) {
  basis <- matrix(0,d,d)
  basis[1,1] <- 1
  basis[1:2,2] <- c(1,-2)
  for (i in 3:d) {
    prior <- basis[,i-1]
    basis[,i] <- 2*prior-4*c(0,head(prior,-1))-basis[,i-2]
  }
  basis
}
# The Bernstein coefficient at count k for p^j is choose(k,j)/choose(d,j).
as_bernstein <- function(power,d) {
  vapply(0:d,function(k) {
    j <- 0:min(k,length(power)-1L)
    sum(power[j+1L]*choose(k,j)/choose(d,j))
  },0.0)
}
hazard_coefficients <- function(d) {
  envelope <- log_envelope(d)
  # Multiplication by p shifts every power upward by one.
  power <- c(0,as.vector(power_basis(d)%*%envelope$coefficients))
  beta <- as_bernstein(power,d)
  gamma <- as_bernstein(c(0,1,-2,1),d)
  data.frame(d,k=0:d,weighted_hazard=beta,weight=gamma,margin=envelope$epsilon*(0:d)/d)
}

# Average over every possible count of modified calls in a subsample
# without replacement. Rows are dyads. Return four probability matrices
# in control-favored, control-other, mutant-favored, mutant-other order.
subsample_counts <- function(modified,total,d) {
  stopifnot(min(total)>=d,min(modified)>=0,all(modified<=total))
  probabilities <- vapply(0:d,function(k)
      dhyper(k,as.numeric(modified),as.numeric(total-modified),d),numeric(length(total)))
  target <- as.numeric(modified/total)
  stopifnot(max(abs(rowSums(probabilities)-1))<1e-10,
            max(abs(as.vector(probabilities%*%((0:d)/d))-target))<1e-10)
  n <- nrow(total)
  lapply(seq_len(ncol(total)),function(j) probabilities[(j-1L)*n+seq_len(n),,drop=FALSE])
}
# Conditional on k positives, the first two specified draws can have
# opposite states. Their probability supplies a 4p(1-p) weight, leaving
# d-2 observations for an increasing threshold function.
threshold_scores <- function(probabilities,weighted) {
  d <- ncol(probabilities[[1]])-1L
  one <- function(p) {
    if (weighted) {
      k <- 1:(d-1L)
      p <- sweep(p[,k+1L,drop=FALSE],2L,4*k*(d-k)/(d*(d-1)),"*")
    }
    mass <- if (weighted) rowSums(p) else rep(1,nrow(p))
    tail <- p[,-1,drop=FALSE]
    for (j in (ncol(tail)-1L):1L) tail[,j] <- tail[,j]+tail[,j+1L]
    list(mass=mass,tail=tail)
  }
  scores <- lapply(probabilities,one)
  mass <- do.call(cbind,lapply(scores,"[[","mass"))
  # Apply the same product of four weights to both genotypes. When
  # one weight is zero avoid dividing the expected products by zero.
  weighted_tail <- lapply(1:4,function(j) scores[[j]]$tail*Reduce("*",as.data.frame(mass[,-j])))
  list(mass=Reduce("*",as.data.frame(mass)),control=weighted_tail[[1]]-weighted_tail[[2]],
       mutant=weighted_tail[[3]]-weighted_tail[[4]])
}

# The two products test proportional cumulative exposure across strands.
# Each uses two weighted hazards and two complementary weights. Bound
# the approximation error before forming their log ratio.
hazard_products <- function(probabilities,coefficients) {
  terms <- function(weights) vapply(probabilities,function(p) as.vector(p%*%weights),
                                   numeric(nrow(probabilities[[1]])))
  a <- terms(coefficients$weighted_hazard)
  w <- terms(coefficients$weight)
  margin <- terms(coefficients$margin)
  bounds <- function(i,j,k,l) {
    u <- a[,i]+margin[,i]
    v <- a[,j]+margin[,j]
    weight <- w[,k]*w[,l]
    cbind(point=weight*a[,i]*a[,j],low=weight*(u*v-2*(margin[,i]*v+margin[,j]*u)),high=weight*u*v)
  }
  plus <- bounds(3,2,4,1)
  minus <- bounds(4,1,3,2)
  cbind(positive=plus[,1],negative=minus[,1],pos_low=plus[,2],pos_high=plus[,3],
        neg_low=minus[,2],neg_high=minus[,3])
}
