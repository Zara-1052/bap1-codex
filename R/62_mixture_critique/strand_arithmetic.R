# 62_mixture_critique/strand_arithmetic.R
# Preserve the historical reduction order as a numerical sensitivity.
# This is the 53c and 53d calculation for the four assayed predictors
# only. NumPy supplies elementary log, mean and population SD routines.
# The ordinary 57 and 58 fits use the independently standardized R table.
source("57_em/strand_model.R")

# Return one row of signed scores per eight-base context, in 53d order.
ordered_preferences <- function(tables="53_sequence/tables") {
  np <- reticulate::import("numpy",convert=FALSE)
  column_means <- function(x) reticulate::py_to_r(np$mean(x,axis=0L))
  forward_order <- function(x) np$asfortranarray(x)
  standardize <- function(x) {
    logged <- np$log(forward_order(x))
    center <- column_means(logged)
    spread <- reticulate::py_to_r(np$std(logged,axis=0L))
    centered <- sweep(reticulate::py_to_r(logged),2L,center,"-")
    sweep(centered,2L,spread,"/")
  }

  # The two substrates for methylated C are measured on six-base
  # words. Equalize the two means before averaging their relative rates.
  rates <- readRDS(file.path(tables,"oxidation.rds"))$rates
  measured <- as.matrix(rates[c("TM1","TM2")])
  relative <- sweep(measured,2L,column_means(forward_order(measured)),"/")
  tm <- (relative[,1]+relative[,2])/2
  dnmt <- readRDS(file.path(tables,"methyltransferases.rds"))
  words <- dnmt$denovo$context
  center6 <- substr(words,2,7)
  opposite <- readRDS(file.path(tables,"profiles.rds"))$complement+1L
  activity <- cbind(A=dnmt$denovo$A,B=dnmt$denovo$B,TM=tm[match(center6,rates$context)])
  d1 <- dnmt$maintenance$D1[match(center6,dnmt$maintenance$context)]
  stopifnot(!anyNA(activity),!anyNA(d1),all(opposite[opposite]==seq_along(words)))

  # Each orientation has exactly the same population of words. Its
  # order of addition differs. The ordinal DNMT1 scores are unlogged.
  delta <- standardize(activity)-standardize(activity[opposite,])
  d1_center <- mean(d1)
  d1_z <- (d1-d1_center)/sqrt(mean((d1-d1_center)^2))
  out <- cbind(delta,D1=d1_z-d1_z[opposite])
  dimnames(out) <- list(words,c("A","B","TM","D1"))
  out
}
ordered_design <- function(panel,profiles=ordered_preferences()) {
  x <- cbind(1,profiles[panel$code+1L,],profiles[panel$shift+1L,c("A","TM")])
  dimnames(x) <- list(NULL,strand_terms)
  x
}
