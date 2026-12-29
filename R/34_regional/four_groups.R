# 34_regional/four_groups.R
# Find nonnegative weights on all four extremes, minimizing the sum of
# squared weights while balancing the selected means. Use the original
# numerical kernels for reproducibility near the feasibility boundary.
source("34_regional/mark_context.R")
arm_names <- c("HH","HL","LH","LL")

# The standard deviation divides by n. Column-major reduction preserves
# the source centering order. For constant terms the minimum scale keeps
# a column of zeros in the audit.
standardize_groups <- function(x) {
    np <- reticulate::import("numpy",convert = FALSE)
    if (is.null(dim(x))) {
        values <- np$array(as.double(x))
        center <- reticulate::py_to_r(np$mean(values))
        scale <- reticulate::py_to_r(np$std(values))
        return((x - center) / max(1e-9,scale))
    }
    values <- np$asfortranarray(x,dtype = "float64")
    center <- array_from_file(np$mean(values,axis = 0L))
    scale <- array_from_file(np$std(values,axis = 0L))
    sweep(sweep(x,2L,center),2L,pmax(scale,1e-9),"/")
}

# The first four columns constrain each group to mass one. Three
# orthogonal differences for each variable enforce equal means over the
# four groups. H2AK119ub change itself is matched only between groups
# sharing a change category. H3K36me2 is matched within its own levels.
four_group_design <- function(d,arm,fields,shift,state) {
    stopifnot(length(arm) == nrow(d), all(arm %in% 1:4), !anyDuplicated(fields))
    group <- diag(4L)[arm, ]
    colnames(group) <- arm_names
    signs <- rbind(c(1,1,1),c(1,-1,-1),c(-1,1,-1),c(-1,-1,1))[arm, ]
    z <- standardize_groups(as.matrix(d[, ..fields]))
    balanced <- z[,rep(seq_len(ncol(z)),each = 3L),drop = FALSE] *
                signs[,rep(1:3,ncol(z)),drop = FALSE]
    colnames(balanced) <- paste(rep(fields,each = 3L),c("K","U","interaction"),sep = "_")
    u <- standardize_groups(d[[shift]])
    k <- standardize_groups(d[[state]])
    u_group <- rbind(c(1,0),c(0,1),c(-1,0),c(0,-1))[arm, ]
    k_group <- rbind(c(1,0),c(-1,0),c(0,1),c(0,-1))[arm, ]
    # Equalize both the first and the second moments in each matched pair.
    paired <- cbind(u_group*u,u_group*u^2,k_group*k,k_group*k^2)
    colnames(paired) <- paste(rep(c("U","U2","K","K2"),each = 2L),c("high","low"),sep = "_")
    a <- cbind(group,balanced,paired)
    target <- c(rep(1,4L),rep(0,ncol(a) - 4L))
    stopifnot(all(is.finite(a)))
    list(matrix = a,target = target,standardized = z,group = group)
}

# Solve min ||w||² / 2 subject to t(A) w = b and w >= 0. At a given
# dual coordinate l the implied weights are max(F l,0). The objective
# gradient is t(F) w - c. F and c express A and b in an orthogonal basis.
minimum_square_weights <- function(a,b) {
    np <- reticulate::import("numpy",convert = FALSE)
    scipy <- reticulate::import("scipy.linalg",convert = FALSE)
    optimizer <- reticulate::import("scipy.optimize",convert = FALSE)
    constraint <- np$ascontiguousarray(a,dtype = "float64")
    target <- np$array(b)
    eigen <- scipy$eigh(np$matmul(constraint$T,constraint))
    values <- array_from_file(eigen[[0L]])
    vectors <- array_from_file(eigen[[1L]])
    retained <- values > max(values)*1e-11
    omitted <- max(c(0,abs(crossprod(b,vectors[,!retained,drop = FALSE]))))
    audit <- list(eigenvalues = values,retained = retained,omitted = omitted,
                  status = "inconsistentConstraints",max_error = NA_real_,gap = NA_real_,iterations = NA_integer_)
    if (omitted > 1e-7) return(audit)
    basis <- sweep(vectors[,retained,drop = FALSE],2L,sqrt(values[retained]),"/")
    rotation <- np$asfortranarray(basis)
    f <- np$matmul(constraint,rotation)
    c <- np$matmul(target,rotation)
    objective <- function(lambda) {
        w <- np$maximum(np$matmul(f,lambda),0)
        value <- np$subtract(np$multiply(.5,np$matmul(w,w)),np$matmul(lambda,c))
        gradient <- np$subtract(np$matmul(f$T,w),c)
        reticulate::tuple(value,gradient)
    }
    fit <- optimizer$minimize(objective,c,method = "L-BFGS-B",jac = TRUE,
             options = reticulate::dict(ftol = 1e-15,gtol = 1e-11,maxiter = 400L,maxcor = 25L))
    beta <- np$matmul(rotation,fit$x)
    w <- np$maximum(np$matmul(constraint,beta),0)
    audit$iterations <- as.integer(reticulate::py_to_r(fit$nit))
    audit$message <- reticulate::py_to_r(fit$message)
    audit$beta <- setNames(array_from_file(beta),colnames(a))
    audit$max_error <- max(abs(array_from_file(np$matmul(constraint$T,w)) - b))
    audit$gap <- abs(as.numeric(reticulate::py_to_r(np$matmul(w,w))) -
                     as.numeric(reticulate::py_to_r(np$matmul(beta,target))))
    result <- array_from_file(w)
    # Preserve failed comparisons. Their last iterate is not a feasible
    # estimate. The original acceptance test is on constraints and duality.
    audit$status <- "insufficientOverlap"
    if (!all(is.finite(result)) || audit$max_error > 1e-5 || audit$gap > 1e-6) return(audit)
    # Independent check in R with the original constraint columns.
    stopifnot(all(result >= 0),max(abs(crossprod(a,result) - b)) <= 1e-5,
              abs(sum(result^2) - sum(audit$beta*b)) <= 1e-6)
    audit$status <- "ok"
    audit$weight <- result
    audit
}

# After acceptance use the normalized mass in each group. An effective
# size of 1/sum(w²) can be much smaller than the number with positive mass.
arm_balance <- function(d,arm,design,fit) {
    stopifnot(fit$status == "ok")
    np <- reticulate::import("numpy",convert = FALSE)
    w <- design$group * fit$weight
    sums <- array_from_file(np$sum(np$ascontiguousarray(w),axis = 0L))
    w <- sweep(w,2L,sums,"/")
    z <- design$standardized
    after <- crossprod(w,z)
    before <- rowsum(z,arm,reorder = TRUE) / tabulate(arm,4L)
    span <- function(x) apply(x,2L,function(v) max(v) - min(v))
    stopifnot(max(span(after)) < 1e-5,all(abs(colSums(w) - 1) < 1e-10))
    diagnostics <- data.table(feature = colnames(z),range_before = span(before),range_after = span(after),
                              as.data.table(t(after)))
    list(weights = data.table(d[, .(chrom,start)],arm = arm_names[arm],weight = rowSums(w)),
         effective = 1/colSums(w^2),largest = max(w),diagnostics = diagnostics)
}
