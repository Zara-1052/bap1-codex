# 29_me1_design/point_assignment.R
# The figure can contain visually inseparable points. The
# assignment proves that all observations fit the graphic within
# the stated bound. It need not provide a unique point identity.
source("29_me1_design/page_geometry.R")
spatial <- reticulate::import("scipy.spatial",convert=FALSE)
optimize <- reticulate::import("scipy.optimize",convert=FALSE)
sparse <- reticulate::import("scipy.sparse",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
# Use the native neighbor index for Euclidean support, then
# check each reported distance against both original axes.
nearby_points <- function(predicted,observed,tol) {
  first <- spatial$cKDTree(predicted)
  last <- spatial$cKDTree(observed)
  edges <- first$sparse_distance_matrix(last,max_distance=tol,output_type="coo_matrix")
  i <- array_from_file(edges$row)+1L
  j <- array_from_file(edges$col)+1L
  gap <- sqrt(rowSums((predicted[i,,drop=FALSE]-observed[j,,drop=FALSE])^2))
  stopifnot(all(gap<=tol+1e-12))
  data.table(i,j)
}
point_distance <- function(a,b) sqrt(rowSums((a-b)^2))

# The first approach used a single assignment across all
# same-color links. Maximum cardinality ignores the residual
# distance as long as it is within the chosen tolerance.
global_assignment <- function(a,b,status,color,tol,previous=NULL) {
  edges <- nearby_points(a,b,tol)
  use <- status[edges$i]==color[edges$j]
  i <- edges$i[use]-1L
  j <- edges$j[use]-1L
  if (!is.null(previous)) {
    # A complete matching remains a maximum-cardinality
    # matching in every larger graph. Test each of its links
    # directly and count the additional edges independently.
    stopifnot(!anyDuplicated(previous),length(previous)==nrow(a),
         all(status==color[previous]),all(point_distance(a,b[previous,])<=tol))
    return(list(assigned=previous,n_links=length(i)))
  }
  values <- np$ones(as.integer(length(i)),dtype="i1")
  index <- reticulate::tuple(np$array(i),np$array(j))
  graph <- sparse$csr_matrix(reticulate::tuple(values,index),shape=reticulate::tuple(nrow(a),nrow(b)))
  matched <- array_from_file(sparse$csgraph$maximum_bipartite_matching(graph,perm_type="column"))+1L
  list(assigned=matched,n_links=length(i))
}

# Compare one connected component at a time. Tied FDR values
# often admit a direct sorted assignment. For unresolved small
# components minimize total distance with unsupported edges
# given a prohibitive cost. Large groups retain the source's
# ordered partial assignment to avoid a dense distance matrix.
component_matching <- function(a,b,tol) {
  n <- nrow(a)
  stopifnot(nrow(b)==n)
  edges <- nearby_points(a,b,tol)
  graph <- igraph::make_empty_graph(2L*n,directed=FALSE)
  graph <- igraph::add_edges(graph,as.vector(rbind(edges$i,edges$j+n)))
  membership <- igraph::components(graph)$membership
  clusters <- split(seq_along(membership),membership)
  assigned <- integer(n)
  sizes <- lengths(clusters)
  how <- character(length(clusters))
  for (k in seq_along(clusters)) {
    block <- clusters[[k]]
    l <- block[block<=n]
    r <- block[block>n]-n
    if (!length(l) || !length(r)) {
      how[k] <- "absent"
      next
    }
    if (length(l)==1L && length(r)==1L) {
      assigned[l] <- r
      how[k] <- "single"
      next
    }
    u <- l[order(a[l,1L],a[l,2L],method="radix")]
    v <- r[order(b[r,1L],b[r,2L],method="radix")]
    if (length(u)==length(v) && all(rowSums((a[u,,drop=FALSE]-b[v,,drop=FALSE])^2)<=tol^2)) {
      assigned[u] <- v
      how[k] <- "sorted"
      next
    }
    if (as.numeric(length(l))*length(r)>2e6) {
      j <- 1L
      for (row in u) {
        while (j<=length(v) && b[v[j],1L]<a[row,1L]-tol) j <- j+1L
        if (j<=length(v) && sum((a[row,]-b[v[j],])^2)<=tol^2) {
          assigned[row] <- v[j]
          j <- j+1L
        }
      }
      how[k] <- "partial"
      next
    }
    distance <- array_from_file(np$hypot(outer(a[l,1L],b[r,1L],"-"),outer(a[l,2L],b[r,2L],"-")))
    cost <- distance
    cost[distance>tol] <- 100000
    picked <- optimize$linear_sum_assignment(cost)
    lhs <- array_from_file(picked[[0L]])+1L
    rhs <- array_from_file(picked[[1L]])+1L
    good <- distance[cbind(lhs,rhs)]<=tol
    assigned[l[lhs[good]]] <- r[rhs[good]]
    how[k] <- "optimized"
  }
  cat(nrow(edges),"links",length(clusters),"components, largest",max(sizes),"symbols\n")
  list(assigned=assigned,summary=data.table(component=seq_along(sizes),size=sizes,rule=how))
}

