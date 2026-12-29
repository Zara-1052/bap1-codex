# 68_response/local_response.R
# Remove tile intercepts before fitting any association. Each tile
# carries unit mass. A full sequence adjustment removes a second set
# of intercepts for the written words on the surviving sites.
source("68_response/response_data.R")
center_in_tile <- function(values,region) {
  n <- rle(region)$lengths
  stopifnot(!is.unsorted(region),length(region)==nrow(values),min(n)>=2L)
  tile <- rep(seq_along(n),n)
  center <- rowsum(values,tile,reorder=FALSE)/n
  list(z=values-center[tile,,drop=FALSE],w=1/n[tile],n=n,tile=tile)
}
weighted_products <- function(centered) {
  g <- crossprod(centered$w*centered$z,centered$z)
  stopifnot(min(diag(g))>=0,all(is.finite(g)))
  (g+t(g))/2
}

# Conditional word effects are identified only up to an additive
# constant in each connected component. Link a window and a word
# whenever at least one of its sites has that sequence. Drop the
# most frequent word by tile mass in each component as its reference.
word_products <- function(values,region,word) {
  fit <- center_in_tile(values,region)
  labels <- sort(unique(word))
  k <- match(word,labels)
  n <- length(labels)
  occupancy <- Matrix::sparseMatrix(i=fit$tile,j=k,x=fit$w,dims=c(length(fit$n),n))
  graph <- igraph::graph_from_edgelist(cbind(k,n+fit$tile),directed=FALSE)
  comp <- igraph::components(graph)$membership[seq_len(n)]
  freq <- as.numeric(Matrix::colSums(occupancy))
  references <- vapply(split(seq_len(n),comp),function(rows) rows[which.max(freq[rows])],1L)
  free <- setdiff(seq_len(n),references)

  # After tile demeaning, the cross-product of the word indicators
  # equals their weighted diagonal minus the tile-occupancy products.
  # The outcomes already sum to zero inside every window.
  gram <- -as.matrix(Matrix::crossprod(occupancy))
  diag(gram) <- diag(gram)+freq
  rhs <- rowsum(fit$z*fit$w,k,reorder=TRUE)
  coef <- matrix(0,n,ncol(values))
  root <- chol(gram[free,free,drop=FALSE])
  coef[free,] <- backsolve(root,forwardsolve(t(root),rhs[free,,drop=FALSE]))
  error <- max(abs(gram%*%coef-rhs))
  if (error>=1e-6) stop("Projection residual ",error," on ",n," words")
  projected <- crossprod(fit$z*fit$w,fit$z)-crossprod(rhs,coef)
  stopifnot(max(abs(projected-t(projected)))<1e-5)
  index <- data.frame(tiles=length(fit$n),dyads=nrow(values),words=n,
      components=length(references),df_word=length(free),orthogonality=error)
  choices <- data.frame(code=labels,component=comp,mass=freq,reference=seq_len(n) %in% references)
  list(matrix=(projected+t(projected))/2,index=index,choices=choices)
}
