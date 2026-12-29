# 29_k36/replicate_panels.R
# Label matching and test libraries before ranking any site.
# The 29l0 arrays contain all six pairs. The early exploratory
# comparison withheld me2 pair 4, including its control.
source("29_polycomb/matched_signals.R")
source("29_k36/colocated_signals.R")
split_root <- "29_k36/tables/splits"
k36_marks <- c("k36me2","k36me3")
rna_fit <- c(1L,2L,4L)
rna_held <- c(3L,5L,6L,7L)
rna_names <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
k36_panels <- function(sites,six=FALSE) {
  inputs <- "29_polycomb/tables/connected"
  data <- readRDS(file.path(inputs,"four_input.rds"))$signals
  rna <- readRDS(file.path(inputs,"rna_by_site.rds"))
  i <- match(sites$landmark,data$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(data$landmark),all(data$chrom[i]==sites$chrom),
    all(data$center[i]==sites$center),identical(rna$landmark,data$landmark),identical(colnames(rna$broad),rna_names))
  allowed <- if (six) 1:6 else c(1:3,5:6)
  v <- list(k36me2=data$k[i,,allowed,drop=FALSE],k36me3=data$k36me3[i,,,drop=FALSE],
            rna=rna$broad[i,,drop=FALSE])
  stopifnot(max(abs(rowMeans(v$rna[,8:14])-rowMeans(v$rna[,1:7])-sites$rna_cov_change))<1e-7)
  for (mark in k36_marks) {
    a <- v[[mark]]
    if (mark=="k36me2" && six) next
    if (max(abs(rowMeans(a[,2,])-rowMeans(a[,1,])-sites[[paste0(mark,"_d")]]))>=1e-6)
      stop("Mismatched library panels for ",mark)
  }
  v
}
# The source treated missing values in supplementary near and flank
# measures as unavailable, with a separate denominator per outcome.
split_readouts <- c("e_me3_d","e_me3_c","ub_c","ub_d","ac_c","ac_d","atac_c","atac_d","pc_c","pc_d",
  "rna_cov_mean","rna_cov_change","rna_near_100_change","me3_c","me3_m","me3_d","f_me3_d","focal_d",
  "k36me2_d","k36me3_d","k27me1_d","k27me1_c","z_c","z_d","zub_d","ring_c","ring_d","sum_c","sum_d",
  "hmc_c","hmc_d","mc_d","f_sum_d","f_hmc_d","f_k36me2_d","f_k36me3_d","n_hmc_d","n_sum_d",
  "protein_body","cgi","lnref","lntss","score","baseline","validation","other_baseline","rna_start",
  "rna_test_c","rna_test_m","rna_test")
split_means <- function(d,h,l) {
  x <- as.matrix(d[,..split_readouts])
  storage.mode(x) <- "double"
  observed <- is.finite(x)
  missing <- colnames(x)[colSums(!observed)>0]
  stopifnot(all(grepl("^[nf]_",missing)))
  x[!observed] <- 0
  high <- as.vector(crossprod(h,x)/crossprod(h,observed))
  low <- as.vector(crossprod(l,x)/crossprod(l,observed))
  stopifnot(all(is.finite(high)),all(is.finite(low)))
  data.table(outcome=split_readouts,high,low,diff=high-low)
}
# The location model controls for active-site characteristics plus
# an independent control measurement of the selected mark. The
# expression and region variants progressively add more covariates.
split_design <- function(d,mode) {
  if (mode=="raw") return(site_covariates(d,character()))
  x <- candidate_covariates(d,"loc","k36me2_d")
  add <- "baseline"
  if (mode %in% c("expression","region")) add <- c(add,"rna_start","other_baseline","e_ub_c","e_ac_c",
         "f_ub_c","f_ac_c","pc_c","k27me1_c","z_c")
  if (mode=="region") add <- c(add,"atac_d","pc_d","e_me3_d","e_ub_d","e_ac_d","f_me3_c","f_me3_d",
                     "f_ub_d","f_ac_d","f_k36me2_d","f_k36me3_d")
  for (field in add) {
    values <- as.numeric(d[[field]])
    x <- cbind(x,values)
    colnames(x)[ncol(x)] <- field
    if (field %in% c("rna_start","baseline","other_baseline","z_c")) {
      x <- cbind(x,values^2)
      colnames(x)[ncol(x)] <- paste0(field,"_sq")
    }
  }
  stopifnot(!anyDuplicated(colnames(x)))
  x
}
# Contrasts are mutant minus control at fixed library numbers.
paired_interval <- function(v) {
  n <- length(v)
  point <- mean(v)
  radius <- qt(.975,n-1L)*sd(v)/sqrt(n)
  data.table(estimate=point,lower=point-radius,upper=point+radius,pairs=n,minimum=min(v),maximum=max(v))
}
