# 74_tet_reads/strand_baselines.R
# A strand is compared with the other strand in the deposited tracks.
# In the dyad comparison rate estimates from both measured strands
# enter with equal weight. Use the stored single-precision pair sum.
source("74_tet_reads/common_positions.R")
other_strand <- function(x) as.vector(rbind(x[,2L],x[,1L]))
mean_published <- function(x) {
  observed <- is.finite(x)
  n <- observed[,1]+observed[,2]
  x[!observed] <- 0
  float32(x[,1]+x[,2])/ifelse(n>0,n,NA_real_)
}
reference_channels <- function(profile) {
  strand <- dyad <- list()
  for (stage in c("p7","wt","tk")) {
    m <- profile$raw[,,stage,"m"]
    h <- profile$raw[,,stage,"h"]
    stopifnot(identical(is.finite(m),is.finite(h)))
    label <- toupper(stage)
    strand[[label]] <- list(m=other_strand(m),h=other_strand(h))
    dyad[[label]] <- list(m=mean_published(m),h=mean_published(h))
  }

  # P7 matching does not require the adult track. Missing P7
  # affects only this part of the analysis. Keep all 64 labels.
  density <- rep(density_band(profile$pos,profile$pos),each=2L)
  methyl <- strand$P7$m
  total <- float32(methyl+strand$P7$h)
  state <- 16L*density+4L*fraction_band(total)+fraction_band(methyl)
  stopifnot(identical(is.finite(state),is.finite(methyl)))
  list(strand=strand,dyad=dyad,state=state,m=methyl,s=total)
}
