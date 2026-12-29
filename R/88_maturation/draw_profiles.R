# 88_maturation/draw_profiles.R
source("88_maturation/reference_ranges.R")

# Return a list indexed by biological group and spatial comparison.
# Within each, rows are repeated chromosome samples, columns are
# assignment labels, and the third index names a measured profile.
# The first row always counts every chromosome once.
profile_draws <- function(origin,arms,columns,draws) {
  assignments <- sort(unique(origin$assignment))
  stopifnot(length(assignments)==8L,!anyDuplicated(origin[c("assignment","arm","band","chrom")]))
  values <- list()
  for (g in arms) {
    zones <- list()
    for (band in names(bands)) {
      table <- origin[origin$arm==g & origin$band==band,]
      result <- array(0,c(nrow(draws),length(assignments),length(columns)),
             dimnames=list(NULL,assignments,columns))
      for (i in seq_along(assignments)) {
        q <- table[table$assignment==assignments[i],]
        q <- q[order(q$chrom),]
        stopifnot(identical(as.integer(q$chrom),1:19))
        numerator <- as.matrix(q[c("weight",columns)])
        stopifnot(all(is.finite(numerator)))
        result[,i,] <- resampled_means(numerator,draws)
      }
      zones[[band]] <- result
    }
    values[[g]] <- zones
  }
  # Ac minus KR, or below minus gain for the RING1B comparison.
  values$difference <- Map(`-`,values[[arms[2]]],values[[arms[1]]])
  for (g in names(values)) {
    values[[g]]$core_mid <- values[[g]]$core-values[[g]]$mid
    values[[g]]$core_outer <- values[[g]]$core-values[[g]]$outer
  }
  values
}

# Each assignment can choose its own most favorable replacement.
# Keep these extrema inside the assignment mean. The measured
# response is averaged across assignments before taking its magnitude.
exchange_range <- function(profiles,labels) {
  alternatives <- profiles[,,labels,drop=FALSE]
  all <- matrix(alternatives,ncol=length(labels))
  width <- matrix(matrixStats::rowMaxs(all)-matrixStats::rowMins(all),ncol=dim(profiles)[2])
  measured <- profiles[,,"adult_M"]-profiles[,,"adult_C"]
  point <- alternatives[1,,]
  selection <- data.frame(assignment=rownames(point),
        low=labels[apply(point,1,which.min)],high=labels[apply(point,1,which.max)],
        observed=measured[1,],span=width[1,],excess=abs(measured[1,])-width[1,],row.names=NULL)
  obs <- rowMeans(measured)
  span <- rowMeans(width)
  list(assignments=selection,estimates=list(observed=obs,span=span,excess=abs(obs)-span))
}
