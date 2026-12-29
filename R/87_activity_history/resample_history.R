# 87_activity_history/resample_history.R
# Fixed labels for resampling within a genotype. Rows in each list
# are indices into the same ordered response vector, not new animals.
library_cells <- function(samples,scheme) {
  strata <- if (scheme=="A") samples$stage else samples$collection
  levels <- if (scheme=="A") c("P12","adult") else sort(unique(strata),method="radix")
  cells <- list()
  for (level in levels) for (g in c("ctrl","mut"))
    cells[[paste(level,g)]] <- which(strata==level & samples$gt==g)
  cells
}
# NumPy supplies PCG64 integer draws only. Columns are repeats.
# The first cell in each repeat is exhausted before the next begins.
# The same construction works for a cell of libraries or a tail of sites.
draw_cells <- function(cells,B,rng) {
  n <- lengths(cells)
  stopifnot(all(n>0))
  upper <- rep(n,n)
  offsets <- rep(cumsum(n)-n,n)
  ids <- as.integer(unlist(cells,use.names=FALSE))
  np <- reticulate::import("numpy",convert=FALSE)
  draw <- rng$integers(0L,np$array(as.integer(upper)),size=reticulate::tuple(as.integer(B),length(upper)))
  local <- t(reticulate::py_to_r(draw))
  matrix(ids[local+offsets+1L],nrow=length(ids))
}
# Zero-based original panel positions in draw order. The hash allows
# an audit of every site choice without retaining a GB of index arrays.
choice_hash <- function(ix)
  digest::digest(writeBin(as.integer(ix)-1L,raw(),size=4L,endian="little"),
                 algo="sha256",serialize=FALSE)

# The labels and design are fixed across repeats, so the first row
# of the OLS projection can be applied to all responses at once.
# Input rows correspond to libraries, columns to repeated draws.
repeat_effects <- function(signal,samples,adjust) {
  stage_effect <- function(stage) {
    i <- samples$stage==stage
    mut <- samples$gt[i]=="mut"
    y <- signal[i,,drop=FALSE]
    if (!adjust) return(colMeans(y[mut,,drop=FALSE])-colMeans(y[!mut,,drop=FALSE]))
    design <- history_design(mut,samples$collection[i])
    projection <- solve(crossprod(design),t(design))[1,]
    as.numeric(projection %*% y)
  }
  P12 <- stage_effect("P12")
  adult <- stage_effect("adult")
  cbind(P12,adult,interaction=adult-P12)
}
# Draw whole sites inside each arm separately. On selection a site
# inherits its original weight once per appearance. Normalize each
# arm to sum to one, holding libraries fixed. Only the ratio of means
# and the mean log with offset 1 had a site bootstrap.
resample_sites <- function(n,pairs,est,B,rng) {
  arms <- do.call(cbind,pairs)
  cells <- lapply(seq_len(ncol(arms)),function(j) which(arms[,j]>0))
  picked <- draw_cells(cells,B,rng)
  bounds <- c(0L,cumsum(lengths(cells)))
  arm_means <- vector("list",length(cells))
  for (k in seq_along(cells)) {
    rows <- cells[[k]]
    in_draw <- seq.int(bounds[k]+1L,bounds[k+1L])
    # Compute multiplicities among draws for one tail at a time.
    local <- integer(nrow(n))
    local[rows] <- seq_along(rows)
    times <- vapply(seq_len(B),function(b)
        tabulate(local[picked[in_draw,b]],nbins=length(rows)),integer(length(rows)))
    weighted <- times*arms[rows,k]
    y <- n[rows,,drop=FALSE]
    if (est=="MoL_p1") y <- log2(y+1)
    means <- sweep(crossprod(y,weighted),2,colSums(weighted),"/")
    arm_means[[k]] <- if (est=="RoM") log2(means) else means
  }
  ratio <- arm_means[[1]]-arm_means[[2]]
  if (length(pairs)==2) ratio <- ratio-(arm_means[[3]]-arm_means[[4]])
  list(value=ratio,hash=choice_hash(picked))
}
jackknife_se <- function(y) sqrt((length(y)-1)/length(y)*sum((y-mean(y))^2))
