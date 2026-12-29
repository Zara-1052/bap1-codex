# 89_kinetics/historical/section_89e2_matrix_failure.R
# Why did the first numerical check disagree at nearly equal rates?
# Unit is a synthetic transition with a known initial composition.
# Inputs are the rates, time and initial vector used by the algebra test.
# Outputs are 89_kinetics/historical/triangular.tsv and matrix_species.tsv.
# Working directory is research/R
# Rscript 89_kinetics/historical/section_89e2_matrix_failure.R

source("89_kinetics/two_steps.R")
source("shared/precision.R")
source("shared/formats.R")
scipy <- reticulate::import("scipy")
cat("SciPy",scipy$`__version__`,"\n")
folder <- "89_kinetics/historical"
initial <- c(U=38,M=50,H=12)
t <- 5

# 1. The original test first generated a control endpoint at rates (1,1)
# and recovered the rates by bracketing. Use that same bracketing routine
# and tolerance so the second rate can differ from 1 in the last bits.
test_matrix <- function(path) {
  ordering <- sequence_of_states(path)
  start <- initial[ordering]
  end <- chain(start,1,1,t=1)[1, ]
  a <- log(start[[1]]/end[[1]])
  gap <- function(b) chain(start,a,b,t=1)[1,2]-end[[2]]
  b <- scipy$optimize$brentq(gap,0,1e4,xtol=1e-11)
  reference <- chain(start,a,b,t)[1, ]

  # 2. Compare two orderings of the same states in the same software.
  # Exact arithmetic would preserve the sum in both. Also integrate in R.
  g <- generator(path,a,b)[ordering,ordering]
  permute <- diag(3)[c(2,1,3), ]
  triangular <- scipy$linalg$expm(g*t) %*% start
  full <- t(permute) %*% scipy$linalg$expm(permute %*% g %*% t(permute)*t) %*% permute %*% start
  numerical <- integrate_states(g,start,t)
  stopifnot(max(abs(full-reference)) < 1e-9,max(abs(numerical-reference)) < 1e-9)
  data.frame(path,a,b,t,state=ordering,initial=as.numeric(start),closed_form=as.numeric(reference),
             triangular=as.numeric(triangular),permuted=as.numeric(full),integrated=as.numeric(numerical))
}
estimates <- dplyr::bind_rows(lapply(c("loss","gain"),test_matrix))
summary <- dplyr::summarise(dplyr::group_by(estimates,path,a,b,t),
            triangular_sum=sum(triangular),permuted_sum=sum(permuted),
            maximum_error=max(abs(closed_form-triangular)),
            corrected_error=max(abs(closed_form-permuted)),integrated_error=max(abs(closed_form-integrated)),
            .groups="drop")
print(as.data.frame(summary),digits=17)
write_precise(estimates,file.path(folder,"matrix_species.tsv"))
write_precise(summary,file.path(folder,"triangular.tsv"))
cat("The control fit uses the closed form. These synthetic errors apply to the diagnostic only.\n")
