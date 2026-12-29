# Rscript verification/contacts/check_34x_solver.R
# Repeat the synthetic comparison with a direct primal SLSQP solve.
# The primary evidence remains check_34x1 on every observed genomic arm.
suppressPackageStartupMessages(library(data.table))
source("34_regional/four_groups.R")
np <- reticulate::import("numpy",convert = FALSE)
scipy <- reticulate::import("scipy.optimize",convert = FALSE)
n <- 240L
x <- as.data.table(array_from_file(np$random$default_rng(917L)$normal(size = reticulate::tuple(n,5L))))
setnames(x,letters[1:5])
arm <- rep(1:4,length.out = n)
x[arm == 3L,a := a + .3]
design <- four_group_design(x,arm,letters[1:3],"d","e")
fit <- minimum_square_weights(design$matrix,design$target)
stopifnot(fit$status == "ok")
a <- np$ascontiguousarray(design$matrix)
b <- np$array(design$target)
objective <- function(w) reticulate::tuple(np$multiply(.5,np$matmul(w,w)),w)
constraints <- reticulate::dict(type = "eq",fun = function(w) np$subtract(np$matmul(a$T,w),b),
                               jac = function(w) a$T)
ref <- scipy$minimize(objective,np$array(rep(4/n,n)),jac = TRUE,method = "SLSQP",constraints = constraints,
    bounds = rep(list(reticulate::tuple(0,NULL)),n),options = reticulate::dict(ftol = 1e-11))
stopifnot(reticulate::py_to_r(ref$success))
value <- array_from_file(ref$x)
results <- data.table(arm,dual = fit$weight,primal = value,difference = value - fit$weight)
stopifnot(max(abs(results$difference)) <= 1e-6)
cat("Maximum weight difference",max(abs(results$difference)),"constraint error",fit$max_error,"\n")
write_precise(results,"verification/contacts/34x_solver.tsv")
