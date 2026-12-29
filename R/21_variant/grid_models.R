# 21_variant/grid_models.R
# Each training fold omits an entire chromosome. The mean response under
# exchanging the two arms is zero, so all predictors reverse sign and
# there is no intercept.
family_names <- c("ub","ac","atac","z","zac","zub","me3","ring","k36me2","k36me3")
grid_targets <- c("mc","hmc","sum","share")
regional_terms <- c("rna","pc")

# Measurement columns in the grid are float32. The stored sequence ratios
# and logged counts were rounded before building the double-precision design.
# This specific logarithm is evaluated directly in single precision in
# the archived design. The usual R log2 followed by storage as a float can
# round differently. Use NumPy as a scalar mathematical library for this
# primitive only. Predictors, interactions and fitting are computed below.
single_log2 <- function(x) {
  np <- reticulate::import("numpy",convert=FALSE)
  as.numeric(reticulate::py_to_r(np$log2(np$asarray(x,dtype="float32"))))
}
grid_covariates <- function(d,chip,dna,additions,families) {
  arms <- list()
  for (key in c("nref","ncg","fraction","gc")) {
    if (key == "fraction") {
      left <- single_precision(d$ncg_L / d$nref_L)
      right <- single_precision(d$ncg_R / d$nref_R)
    } else {
      left <- d[[paste0(key,"_L")]]
      right <- d[[paste0(key,"_R")]]
    }
    if (key %in% c("nref","ncg")) {
      left <- single_log2(left)
      right <- single_log2(right)
    }
    arms[[key]] <- cbind(left,right)
  }
  early <- c("e_sum","e_hmc","e_ub","e_ac","e_me3")
  for (key in early) arms[[key]] <- baseline_arms(d,paste0(key,"_ctrl"))
  for (key in c("sum","hmc",families,additions)) {
    part <- if (key %in% c("sum","hmc")) other_half[[dna]] else other_half[[chip]]
    arms[[key]] <- baseline_arms(d,paste0(key,"_",part,"ctrl"))
  }
  columns <- list()
  for (name in names(arms)) {
    z <- arms[[name]]
    columns[[name]] <- z[,2]-z[,1]
    columns[[paste0(name,"_square")]] <- z[,2]^2-z[,1]^2
  }
  interactions <- c("sum*hmc","sum*gc","e_sum*e_hmc","e_sum*sum","sum*ac","sum*ub","hmc*ub",
                    "sum*z","atac*ac","ub*k36me2","ub*me3","ac*ub","ac*z","hmc*ac")
  for (name in interactions) {
    pair <- strsplit(name,"*",fixed=TRUE)[[1]]
    product <- arms[[pair[1]]] * arms[[pair[2]]]
    columns[[name]] <- product[,2]-product[,1]
  }
  do.call(cbind,columns)
}

# Return a design with genotype changes first, then starting-state terms
# (if requested), and the four outcomes last. Preserve the actual matrix
# for direct holdout checks instead of recomputing it from the Gram matrix.
grid_design <- function(d,chip,dna,extra=character(),adjust=TRUE,families=family_names) {
  labels <- c(families,extra)
  effects <- as.matrix(d[,paste0(labels,"_",chip),with=FALSE])
  y <- as.matrix(d[,paste0(grid_targets,"_",dna),with=FALSE])
  baseline <- if (adjust) grid_covariates(d,chip,dna,extra,families) else NULL
  all <- cbind(effects,baseline,y)
  stopifnot(all(is.finite(all)))
  by_chromosome <- split(seq_len(nrow(d)),factor(d$chrom,levels=chromosomes_mm10))
  grams <- lapply(by_chromosome,function(index) {
    stopifnot(length(index)>0L,length(index)<nrow(d))
    crossprod(all[index,,drop=FALSE])
  })
  list(labels=labels,grams=grams,design=all,chrom=d$chrom)
}

# Solve all four target regressions for one subset of predictors. Scale
# each by its training norm. The ridge penalty equals 0.0001 times each
# raw diagonal of X'X. Return the error on the excluded chromosome and
# the coefficients in standardized units.
score_holdout <- function(training, test, predictors, targets, penalty) {
  if (!length(predictors)) return(list(error=diag(test)[targets],beta=NULL))
  magnitude <- sqrt(diag(training))
  stopifnot(all(magnitude > 0))
  normalized <- training / outer(magnitude,magnitude)
  hessian <- normalized[predictors,predictors,drop=FALSE] + diag(penalty,length(predictors))
  rhs <- normalized[predictors,targets,drop=FALSE]
  beta <- solve(hessian,rhs)
  raw <- beta * outer(1/magnitude[predictors],magnitude[targets])
  contrast <- rbind(-raw,diag(length(targets)))
  chosen <- c(predictors,targets)
  residual <- test[chosen,chosen,drop=FALSE] %*% contrast
  error <- colSums(contrast * residual)
  stopifnot(min(error) >= -1e-6)
  list(error=error,beta=beta)
}

# The repeated holdouts differ only in which chromosome's cross-products
# are left out of training. Compare adding one assay first and adding it
# last, holding the eligible sample fixed for every comparison.
chromosome_predictions <- function(input, penalty=1e-4) {
  total <- Reduce("+",input$grams)
  labels <- input$labels
  targets <- nrow(total) + seq_along(grid_targets) - length(grid_targets)
  full <- seq_len(nrow(total)-length(grid_targets))
  baseline <- setdiff(full,seq_along(labels))
  fits <- lapply(chromosomes_mm10,function(chr) {
    test <- input$grams[[chr]]
    training <- total - test
    score <- function(indices) score_holdout(training,test,indices,targets,penalty)
    joint <- score(full)
    base <- score(baseline)
    rbindlist(lapply(seq_along(labels),function(i) {
      omitted <- score(full[full != i])
      added <- score(c(i,baseline))
      data.table(chrom=chr,mark=labels[i],target=grid_targets,zero_error=diag(test)[targets],
                 base_error=base$error,full_error=joint$error,omit_error=omitted$error,
                 add_error=added$error,joint_coefficient=joint$beta[i,],coefficient=added$beta[1,])
    }))
  })
  result <- rbindlist(fits)
  stopifnot(all(result$zero_error>0))
  result
}

# Independent check on chromosome 1 with explicit ridge rows in a QR
# least-squares fit. No held-out Gram matrix is used to calculate errors.
direct_grid_fit <- function(input,predictions,penalty=1e-4) {
  held <- input$chrom == "chr1"
  design <- input$design
  full <- seq_len(ncol(design)-length(grid_targets))
  targets <- setdiff(seq_len(ncol(design)),full)
  base <- setdiff(full,seq_along(input$labels))
  compare <- list(full_error=full,omit_error=full[-1],add_error=c(1L,base))
  selected <- predictions[chrom=="chr1" & mark==input$labels[1]]
  stopifnot(identical(selected$target,grid_targets))
  rbindlist(lapply(names(compare),function(field) {
    pred <- compare[[field]]
    x <- design[!held,pred,drop=FALSE]
    y <- design[!held,targets,drop=FALSE]
    ridge <- sqrt(colSums(x^2) * penalty)
    b <- qr.solve(rbind(x,diag(ridge,nrow=length(pred))),
                  rbind(y,matrix(0,nrow=length(pred),ncol=length(targets))))
    residual <- design[held,targets,drop=FALSE] - design[held,pred,drop=FALSE] %*% b
    direct <- colSums(residual^2)
    stored <- selected[[field]]
    stopifnot(all(abs(direct - stored) <= 1e-7 + 5e-7 * abs(stored)))
    data.table(model_error=field,target=grid_targets,direct=direct,from_gram=stored,
               gap=abs(direct-stored))
  }))
}

# Positive increments mean less squared error than the model without the
# assay. Divide by held-out sum of squared responses around the zero null.
# Chromosome weights are fixed draws from section 21d. Each row of
# coefficients is a fitted slope and the summary reports its mean.
summarize_predictions <- function(predictions,n,draws) {
  predictions[,{
    idx <- match(chromosomes_mm10,chrom)
    stopifnot(!anyNA(idx),.N==19L)
    total <- zero_error[idx]
    denominator <- sum(total)
    first <- (base_error - add_error)[idx]
    last <- (omit_error - full_error)[idx]
    relative <- function(x) quantile(as.vector(draws %*% x) / as.vector(draws %*% total),
                                     c(.025,.975),type=7L,names=FALSE)
    interval_first <- relative(first)
    interval_last <- relative(last)
    list(n=n, baseline=1-sum(base_error)/denominator, full=1-sum(full_error)/denominator,
         first=sum(first)/denominator,first_low=interval_first[1],first_high=interval_first[2],
         first_sign=mean(coefficient),last=sum(last)/denominator,last_low=interval_last[1],
         last_high=interval_last[2],last_sign=mean(joint_coefficient),positive=sum(last>0))
  },by=.(mark,target)]
}

# Linear and rank correlations in the retained observations, before modeling.
grid_correlations <- function(d,w,extra) {
  fields <- c(family_names,extra,grid_targets)
  labels <- c(fields,paste0(fields,"_A"),paste0(fields,"_B"))
  x <- as.matrix(d[, ..labels])
  linear <- cor(x)
  ranks <- cor(apply(x,2,rank,ties.method="average"))
  rbindlist(lapply(fields,function(name) {
    first <- paste0(name,"_A")
    second <- paste0(name,"_B")
    summary <- list(arm_kb=w,n=nrow(x),assay=name,split_r=linear[first,second],
                    split_rank=ranks[first,second])
    for (k in fields) {
      summary[[paste0("r_",k)]] <- linear[name,k]
      summary[[paste0("rho_",k)]] <- ranks[name,k]
    }
    as.data.table(summary)
  }))
}
