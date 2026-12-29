# 49_four_dna/refit_groups.R
# Match all four histone groups on control DNA while preserving the
# original cut in the parent population. The control fold and test fold
# are switched, keeping the same genomic region on both sides.
source("49_four_dna/site_sets.R")
source("29_polycomb/four_groups.R")
source("29_polycomb/cross_design.R")

# One control half per age contributes a female and male measurement.
# Balance total and 5hmCG. Because total contains untyped calls, the
# remaining fraction is not exactly the measured 5mCG.
training_DNA <- function(dna,train,model) {
  if (model=="original") return(list())
  values <- list()
  for (label in names(dna)) for (age in c("early","adult")) for (form in c("T","H")) {
    i <- c(train,train+2L)+if (age=="adult") 8L else 0L
    field <- paste(label,age,form,sep="_")
    values[[field]] <- rowMeans(dna[[label]][[form]][,i])
    if (model=="squares") values[[paste0(field,"_sq")]] <- values[[field]]^2
  }
  values
}

# Nominations include all rows, including sites later removed because
# a flank or another measurement was unavailable. Store both support
# and the actual all-site group labels so ties can be inspected.
classify_marks <- function(design,rotation) {
  row <- design$plan[rotation, ]
  selected <- group_features(design$d,design$m,design$k,row[,1:8])
  stopifnot(abs(selected$keys$threshold_m-row$threshold_m)<1e-12,
            abs(selected$keys$threshold_k-row$threshold_k)<1e-12)
  list(sites=selected$data,split=row$split,fold=row$fold,
       # S8 is mutant library 4. Keeping its pair in the baseline set
       # uses control 4 alone. The other two roles use both genotypes.
       without_S8=4L %in% pair_ids(row$baseline_k_ids))
}
fit_panel <- function(design,cohort,model,minimum) {
  train <- if (model=="original") 1L else 1:2
  extra <- lapply(train,function(i) training_DNA(cohort$dna,i,model))
  control <- c(design$common,names(extra[[1]]))
  if (model %in% c("tri","rna")) control <- c(control,"tri_c","tri_d","tri_c_sq","tri_d_sq")
  if (model=="rna") control <- c(control,"training_rna")
  probes <- c("checked_m","checked_k","held_control_m","held_control_k","tri_c","tri_d","held_rna")
  if ("training_rna" %in% names(design$d)) probes <- c(probes,"training_rna")
  n <- nrow(cohort$sites)
  rotations <- nrow(design$plan)
  ok <- rep(TRUE,rotations)
  restricted <- logical(rotations)
  estimates <- lapply(train,function(i) vector("list",rotations))
  fits <- checks <- list()
  groups <- matrix(NA_integer_,n,rotations,dimnames=list(cohort$sites$landmark,NULL))
  for (j in seq_len(rotations)) {
    chosen <- classify_marks(design,j)
    x <- chosen$sites[cohort$included, ]
    groups[,j] <- x$group
    restricted[j] <- chosen$without_S8
    stopifnot(identical(x$landmark,cohort$sites$landmark))
    for (i in train) {
      d <- if (length(extra[[i]])) cbind(x,data.table::as.data.table(extra[[i]])) else x
      id <- data.frame(rotation=j-1L,split=chosen$split,fold=chosen$fold,train=i,without_S8=restricted[j])
      fit <- tryCatch(balance(d,d$group,common=control,within_u=design$within_u,
                              within_k=design$within_k,min_ess=minimum),NoSupport=function(e) e)
      if (inherits(fit,"NoSupport")) {
        ok[j] <- FALSE
        fits[[length(fits)+1L]] <- data.frame(id,error=conditionMessage(fit))
        next
      }
      w <- fit$weights
      colnames(w) <- four_arms
      estimates[[i]][[j]] <- w
      fits[[length(fits)+1L]] <- data.frame(id,error=NA_character_,as.data.frame(fit$status))
      observed <- crossprod(w,as.matrix(d[,probes,with=FALSE]))
      checks[[length(checks)+1L]] <- data.frame(id,arm=four_arms,n=tabulate(d$group+1L,nbins=4L),
               ess=1/colSums(w^2),observed,row.names=NULL)
    }
  }

  # Require support in both orientations before pooling a nomination.
  # For the stricter library check keep the 96 rotations that place
  # the designated K36me2 pair in the baseline set.
  stopifnot(any(ok),sum(restricted)==96L)
  policies <- list(all=ok,no_S8=restricted & ok)
  summaries <- list()
  for (policy in names(policies)) for (i in train) {
    use <- which(policies[[policy]])
    if (!length(use)) next
    mean <- Reduce("+",estimates[[i]][use])/length(use)
    stopifnot(max(abs(colSums(mean)-1))<1e-10)
    if (model=="original" && policy=="all")
      stopifnot(all(ok),max(abs(mean-as.matrix(cohort$sites[four_arms])))<1e-9)
    summaries[[length(summaries)+1L]] <- data.frame(mean,landmark=cohort$sites$landmark,
                                   train=i,policy,rotations=length(use))
  }
  list(fits=dplyr::bind_rows(fits),checks=dplyr::bind_rows(checks),weights=dplyr::bind_rows(summaries),
       groups=groups,accepted=ok,restricted=restricted,common=control)
}
