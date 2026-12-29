# 60_composition/panel_scores.R
# Equal-locus laboratory and reference estimates on the 60d grid.
# From research/R run   Rscript 60_composition/section_60h_adult_changes.R

source("60_composition/library_grid.R")
source("60_composition/panel_weights.R")
panel_levels <- function(w,x) {
  stopifnot(nrow(w) == length(x))
  as.numeric(Matrix::crossprod(w,as.numeric(x)))
}
lab_levels <- function(w,kind) {
  vapply(1:8,function(i) {
    z <- read_lab(kind,i)
    if (anyNA(z)) {
      stopifnot(all(Matrix::colSums(w[is.na(z), ,drop = FALSE]) == 0))
      z[is.na(z)] <- 0
    }
    panel_levels(w,z)
  },numeric(ncol(w)))
}

# y has four controls then four mutants, in identical sex-by-batch order.
# The t interval is conditional on these sites and has three degrees of freedom.
genotype_summary <- function(info,y) {
  stopifnot(nrow(info) == nrow(y),ncol(y) == 8,all(is.finite(y)))
  colnames(y) <- pool_labels
  delta <- y[,5:8,drop = FALSE]-y[,1:4,drop = FALSE]
  estimate <- rowMeans(delta)
  se <- apply(delta,1,sd)/2
  half <- qt(.975,3)*se
  data.frame(info,y,control = rowMeans(y[,1:4,drop = FALSE]),mutant = rowMeans(y[,5:8,drop = FALSE]),
    delta = estimate,se,lo = estimate-half,hi = estimate+half,
    min_pair = apply(delta,1,min),max_pair = apply(delta,1,max),row.names = NULL,check.names = FALSE)
}
early_summary <- function(info,w,samples) {
  y <- lab_levels(w,"P12")
  colnames(y) <- samples$early_id
  data.frame(info,y,early_control = rowMeans(y[,1:4,drop = FALSE]),early_mutant = rowMeans(y[,5:8,drop = FALSE]),
             check.names = FALSE,row.names = NULL)
}
