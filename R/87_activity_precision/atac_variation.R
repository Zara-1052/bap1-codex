# 87_activity_precision/atac_variation.R
# ATAC has only two dates, each with replicates within each genotype.
# These replicates estimate a different source of variability.
source("87_activity_precision/omission_intervals.R")
local_terms <- c("cA","cO","mA","mO","eA","eO")
base_terms <- c("U","A","O")
positions <- list(peak=base_terms,plus_mid=c(base_terms,"mA","mO"),
    plus_outer=c(base_terms,"eA","eO"),local=c(base_terms,local_terms),
    local_only=c("U",local_terms),also_U=c(base_terms,local_terms,"cU","mU","eU"),
    separate=c(local_terms,"cU","mU","eU"))
atac_regions <- c("grid","extra","neighbors","broad","within","rich")
atac_peaks <- c(names(positions),paste0(c("local","also_U","separate"),"_B1"),
                                  paste0(c("local","also_U","separate"),"_B2"))

# For p measured bands, build p columns per library. The sample
# covariance divided by n is the scatter divided by n times (n-1).
# A row of this matrix represents one region, before adjustment.
within_collection <- function(meta,signals,terms) {
  values <- list()
  signs <- integer()
  for (day in sort(unique(meta$collection))) for (gt in c("ctrl","mut")) {
    use <- which(meta$collection==day & meta$gt==gt)
    n <- length(use)
    stopifnot(n>=2L)
    cells <- lapply(signals[terms],function(m) {
      a <- m[,use,drop=FALSE]
      average <- Reduce("+",lapply(seq_len(n),function(i) a[,i]))/n
      (a-average)/sqrt(n*(n-1L))
    })
    for (j in seq_along(use)) {
      columns <- vapply(cells,function(y) y[,j],numeric(nrow(cells[[1]])))
      colnames(columns) <- paste(day,gt,j-1L,terms,sep="_")
      values[[length(values)+1L]] <- columns
      signs <- c(signs,if (gt=="mut") 1L else -1L)
    }
  }
  list(values=do.call(cbind,values),signs=signs)
}
# Give half a vote to the change in each date and one quarter to
# each date and genotype when constructing the midpoint.
noise_estimate <- function(gram,p,signs) {
  n <- length(signs)
  stopifnot(nrow(gram)==n*p,ncol(gram)==n*p)
  noise <- matrix(0,2*p,2*p)
  for (i in seq_len(n)) {
    use <- (i-1L)*p+seq_len(p)
    weight <- rbind(signs[i]*.5*diag(p),.25*diag(p))
    noise <- noise+weight%*%gram[use,use,drop=FALSE]%*%t(weight)
  }
  noise
}

# Build the same controls and outcomes as the main study, appending
# library residuals only to measure their joint variation. In within,
# the centering step also applies to every library deviation.
atac_design <- function(data,label) {
  meta <- activity_libraries()
  meta <- meta[meta$arm=="adult_atac", ]
  if (label %in% atac_regions) {
    design <- grid_design(data,label)
    signals <- lapply(data$variation,function(v) v[design$keep,,drop=FALSE])
  } else {
    held <- if (grepl("_B[12]$",label)) as.integer(sub("^.*_B","",label)) else 0L
    terms <- positions[[sub("_B[12]$","",label)]]
    z <- data$controls
    y <- data$outcomes[!startsWith(names(data$outcomes),"batch")]
    if (held>0L) {
      z <- cbind(z,data$other_age[substr(names(data$other_age),2,2)==as.character(3L-held)])
      y <- data$outcomes[paste0("batch",held,"_",c(band_labels,"shape"))]
    }
    design <- make_design(data$sites,data$blocks,y,z,terms,label)
    signals <- data$variation
  }
  terms <- design$terms[endsWith(design$terms,"O")]
  library <- within_collection(meta,signals,terms)
  if (label=="within") {
    group <- paste(design$sites$chrom,design$sites$start%/%1000000L)
    centered <- as.matrix(center_within(library$values,group))
    colnames(centered) <- colnames(library$values)
    library$values <- centered
  }
  design$atac <- terms
  design$signs <- library$signs
  design$n_dna <- ncol(design$outcome)
  design$outcome <- cbind(design$outcome,library$values)
  design
}
