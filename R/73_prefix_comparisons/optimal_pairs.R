# 73_prefix_comparisons/optimal_pairs.R
# Hungarian algorithm for a square cost matrix. Each iteration
# adds one row to the assignment. Store the preceding column so an
# improvement can change several earlier pairs without reusing genes.
minimum_cost <- function(cost) {
  n <- nrow(cost)
  stopifnot(n==ncol(cost),n>0,!anyNA(cost))
  # Column 1 is a temporary start node, absent from the cost table.
  by_column <- integer(n+1L)
  u <- numeric(n)
  v <- numeric(n+1L)
  for (start in seq_len(n)) {
    by_column[1] <- start
    current <- 1L
    visited <- rep(FALSE,n+1L)
    slack <- rep(Inf,n+1L)
    previous <- integer(n+1L)
    repeat {
      visited[current] <- TRUE
      row <- by_column[current]
      open <- which(!visited)
      distance <- cost[row,open-1L]-u[row]-v[open]
      closer <- distance<slack[open]
      slack[open[closer]] <- distance[closer]
      previous[open[closer]] <- current
      current <- open[which.min(slack[open])]
      adjustment <- slack[current]
      if (!is.finite(adjustment)) stop("No feasible assignment for row ",start)
      u[by_column[visited]] <- u[by_column[visited]]+adjustment
      v[visited] <- v[visited]-adjustment
      slack[open] <- slack[open]-adjustment
      if (by_column[current]==0L) break
    }
    while (current!=1L) {
      parent <- previous[current]
      by_column[current] <- by_column[parent]
      current <- parent
    }
  }
  assignment <- order(by_column[-1L])
  # Feasible row and column prices give a lower bound on total cost.
  # Equality on every chosen edge proves the assignment is optimal.
  reduced <- cost-outer(u,v[-1L],"+")
  chosen <- cbind(seq_len(n),assignment)
  stopifnot(all(sort(by_column[-1L])==seq_len(n)),min(reduced)>= -1e-10,
            max(abs(reduced[chosen]))<=1e-10)
  list(column=assignment,objective=sum(cost[chosen]),lower_bound=sum(u)+sum(v[-1L]))
}

# Inputs are row-aligned covariates and the two ordered sets of row
# numbers. Standardize across the entire eligible set, including the
# middle. An unmatched gene has zero cost. Dummy-to-dummy matches
# are impossible, forcing exactly the requested number of real pairs.
match_gene_tails <- function(features,strong,weak,number) {
  k <- length(strong)
  stopifnot(k==length(weak),number<=k,number>0,!anyDuplicated(c(strong,weak)))
  z <- scale(as.matrix(features),center=TRUE,scale=TRUE)
  stopifnot(all(is.finite(z)))
  cost <- matrix(0,k,k)
  for (j in seq_len(ncol(z))) {
    gap <- outer(z[strong,j],z[weak,j],"-")
    cost <- cost+gap^2
  }
  total <- 2L*k-number
  augmented <- matrix(0,total,total)
  augmented[seq_len(k),seq_len(k)] <- cost
  if (total>k) augmented[(k+1L):total,(k+1L):total] <- Inf
  fit <- minimum_cost(augmented)
  i <- which(fit$column[seq_len(k)]<=k)
  j <- fit$column[i]
  stopifnot(length(i)==number)
  pairs <- data.frame(pair=seq_along(i)-1L,strong=strong[i],weak=weak[j],cost=cost[cbind(i,j)])
  list(pairs=pairs,objective=fit$objective,lower_bound=fit$lower_bound,cost=cost,z=z)
}
