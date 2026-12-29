# 65_methylation_panels/section_65p14b_failed_splines.R
# Can a change to numerical order explain the unstable spline coefficients?
# Unit    A failed peak-level fit, with one binary observation per tested peak.
# Inputs  Adult DiffBind concentration columns, 65p05 labels and 65p14 native R fits.
# Outputs 65_methylation_panels/tables/ historical_splines.rds and spline_instability.tsv.
# From research/R in mariner_env run
# Rscript 65_methylation_panels/section_65p14b_failed_splines.R

source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/logit_iterations.R")
g <- read_panel_file("gst_states.rds")
native <- read_panel_file("spline_paths.rds")$fits
pd <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
interpolation <- reticulate::import("scipy.interpolate",convert=FALSE)
keep <- g$mecp2_class!="MeCP2 Up"
pc <- g$pc_broad[keep]
y <- as.numeric(g$mecp2_class[keep]=="MeCP2 Down")
n <- length(y)

# 1. The second verifier fit read a saved peak table again. Use the
# historical text decoder, preserving that additional decimal conversion.
raw <- pd$read_csv(file.path(chip_dir,"mecp2/MeCP2_annotated.txt"),sep="\t",quoting=3L,
                    usecols=as.list(c("seqnames","start","end","Conc","Conc_ctrl")))
points <- reticulate::py_to_r(raw)
stopifnot(all(points$seqnames==g$chr & points$start==g$start & points$end==g$end))
original <- points$Conc[keep]
control <- points$Conc_ctrl[keep]
text <- raw$to_csv(index=FALSE,sep="\t",columns=list("Conc"))
transferred <- reticulate::py_to_r(pd$read_csv(reticulate::import("io",convert=FALSE)$StringIO(text)))$Conc[keep]
cat("Full and second concentration read differ for",sum(original!=transferred),"peaks\n")

# 2. Specify cubic B splines in R and use the original numerical basis
# evaluator. Repeated boundaries and three pooled quartiles yield seven
# basis functions. Drop the first because the model has an intercept.
spline_columns <- function(x) {
  inner <- vapply(c(25,50,75),function(p) reticulate::py_to_r(np$percentile(np$array(x),p)),0)
  knots <- c(rep(min(x),4),inner,rep(max(x),4))
  B <- vapply(2:7,function(j) {
    coefs <- as.numeric(seq_len(7)==j)
    shape <- reticulate::tuple(np$array(knots),np$array(coefs),3L)
    array_from_file(interpolation$splev(np$array(x),shape))
  },numeric(length(x)))
  cbind(1,as.numeric(pc),B)
}

# 3. Preserve binary64 multiplication order through the row-major
# products and solves used in the original optimizer. The likelihood,
# gradient, diagonal addition and stopping decision are explicit here.
# This reproduces an unsuccessful fit, not a valid interval estimate.
repeat_steps <- function(name,strength,limit) {
  design <- spline_columns(strength)
  x <- np$ascontiguousarray(design,dtype="float64")
  response <- np$array(y)
  regularizer <- np$array(diag(1e-10,ncol(design)))
  beta <- np$zeros(ncol(design))
  path <- matrix(0,limit,ncol(design))
  for (iteration in seq_len(limit)) {
    linear <- np$dot(x,beta)
    fitted <- np$divide(1,np$add(1,np$exp(np$negative(linear))))
    weights <- np$multiply(fitted,np$subtract(1,fitted))
    score <- np$divide(np$dot(np$subtract(fitted,response),x),n)
    hessian <- np$divide(np$dot(np$multiply(weights,x$T),x),n)
    next_beta <- np$subtract(beta,np$linalg$solve(np$add(hessian,regularizer),score))
    path[iteration,] <- array_from_file(next_beta)
    difference <- max(abs(path[iteration,]-array_from_file(beta)))
    beta <- next_beta
    if (difference<=1e-8) break
  }
  stopifnot(iteration==limit)
  fitted <- np$divide(1,np$add(1,np$exp(np$negative(np$dot(x,beta)))))
  weights <- np$multiply(fitted,np$subtract(1,fitted))
  hessian <- np$divide(np$dot(np$multiply(weights,x$T),x),n)
  covariance <- reticulate::py_to_r(np$linalg$inv(hessian))/n
  coefficient <- array_from_file(beta)
  half <- qnorm(.975)*sqrt(diag(covariance))
  bounds <- cbind(coefficient-half,coefficient+half)
  probability <- array_from_file(fitted)
  first <- native[[name]]
  estimate <- data.frame(name,limit,basis_delta=max(abs(design-state_design(pc,strength))),
    max_beta_delta=max(abs(first$coef-coefficient)),max_CI_delta=max(abs(first$CI-bounds)),
    max_probability_delta=max(abs(first$probability-probability)),
    native_OR=exp(first$coef[2]),original_order_OR=exp(coefficient[2]),
    original_low=exp(bounds[2,1]),original_high=exp(bounds[2,2]))
  print(estimate,digits=12)
  list(summary=estimate,coef=coefficient,CI=bounds,probability=probability,path=path,strength=strength)
}
initial <- repeat_steps("m1",original,35L)
control_only <- repeat_steps("peak1",control,200L)
pooled <- repeat_steps("peak2",transferred,200L)
attempts <- list(m1=initial,peak1=control_only,peak2=pooled)
write_precise(do.call(rbind,lapply(attempts,function(d) d$summary)),
              file.path(panel_dir,"spline_instability.tsv"))
saveRDS(attempts,file.path(panel_dir,"historical_splines.rds"))
cat("Saved three failed attempts using the original arithmetic order in",panel_dir,"\n")
