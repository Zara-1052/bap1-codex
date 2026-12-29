# 53_sequence/crossed_models.R
# Cross-pool covariance matrices need not be positive definite. Test
# all four screens and every deletion before fitting or reporting a model.
source("53_sequence/crossed_measurements.R")
source("45_acquisition/genomic_intervals.R")
contrast_groups <- data.frame(group=c("loss_ac_loss","gain_both","loss_ac_loss","gain_ac_loss",
                         "ub_gain","atac_loss","loss","P20_high"),
      reference=c("gain_ac_loss","gain_neither","loss_ac","gain_ac","ub_other","atac_gain","gain","P20_low"))
# Rows missing on a chromosome have zero contribution. Store sums and
# counts separately. Only the descriptive covariance divides by windows.
aggregate_cross <- function(source,group) {
  sums <- normalized <- list()
  totals <- matrix(0L,4L,2L,dimnames=list(age_screens,c("tiles","dyads")))
  for (screen in age_screens) {
    rows <- which(source$support$group==group & source$support$split==screen)
    index <- match(autosomes,source$support$chrom[rows])
    samples <- lapply(index,function(j) {
      if (is.na(j)) return(source$values[[1]]*0)
      source$values[[rows[j]]]
    })
    sizes <- cbind(tiles=source$support$n_tiles[rows[index]],dyads=source$support$n_dyads[rows[index]])
    sizes[is.na(sizes)] <- 0L
    weight <- jack_totals(sizes)
    totals[screen, ] <- weight[1, ]
    stopifnot(min(weight[,1])>0)
    all <- Reduce("+",samples)
    sums[[screen]] <- samples
    normalized[[screen]] <- c(list(all/weight[1,1]),
          lapply(1:19,function(i) (all-samples[[i]])/weight[i+1L,1]))
  }
  list(sums=sums,covariance=normalized,observations=totals)
}
# Check the correlation matrix of predictors. Only well-conditioned,
# strictly positive sets proceed. Retain the failed model identity.
fit_cross <- function(matrices,fields) {
  if (!length(fields)) return(list(error="",min_eigen=1,condition=1))
  xx <- lapply(matrices,function(m) m[fields,fields,drop=FALSE])
  if (any(vapply(xx,function(x) min(diag(x))<=0,TRUE)))
    return(list(error="nonpositive variance",min_eigen=NA_real_,condition=NA_real_))
  spectra <- lapply(xx,function(x) {
    scale <- sqrt(diag(x))
    eigen(x/outer(scale,scale),symmetric=TRUE,only.values=TRUE)$values
  })
  smallest <- min(unlist(spectra))
  condition <- if (smallest<=0) Inf else max(vapply(spectra,function(d) max(d)/min(d),0))
  error <- if (smallest<=0) "indefinite" else if (condition>10000) "weak" else ""
  result <- list(error=error,min_eigen=smallest,condition=condition)
  if (error=="") {
    result$slopes <- lapply(seq_along(xx),function(j) {
      xy <- matrices[[j]][fields,targets,drop=FALSE]
      b <- solve(xx[[j]],xy)
      stopifnot(all(abs(xx[[j]]%*%b-xy)<=1e-6+1e-8*abs(xy)))
      b
    })
  }
  result
}
# Evaluate predictions on five held-out sets of autosomes. The risk
# is a cross-product of prediction errors from different sexes. It can
# be negative. Divide by the observed covariance only when positive.
crossed_loss <- function(samples,fields) {
  risk <- matrix(0,4,length(targets),dimnames=list(age_screens,targets))
  for (fold in 0:4) {
    test <- (0:18)%%5L==fold
    train <- lapply(samples,function(x) Reduce("+",x[!test]))
    fit <- fit_cross(train,fields)
    if (fit$error!="") return(list(error=fit$error))
    for (s in 1:4) {
      held <- Reduce("+",samples[[s]][test])
      risk[s, ] <- risk[s, ]+diag(held[targets,targets])
      if (length(fields)) {
        b <- fit$slopes[[s]]
        xx <- held[fields,fields,drop=FALSE]
        xy <- held[fields,targets,drop=FALSE]
        risk[s, ] <- risk[s, ]+colSums(b*(xx%*%b-2*xy))
      }
    }
  }
  list(error="",value=risk)
}
# One matrix for each omission in each screen, with the full estimate
# first. Average the four repeated selections before computing uncertainty.
cross_intervals <- function(info,values,variables) {
  stopifnot(length(values)==80L)
  estimates <- matrix(unlist(values,use.names=FALSE),ncol=80L)
  sets <- split(seq_len(80),rep(1:4,each=20))
  full <- t(estimates[,seq(1,80,20),drop=FALSE])
  average <- t(Reduce("+",lapply(sets,function(i) estimates[,i,drop=FALSE]))/4)
  deviation <- sweep(average[-1, ,drop=FALSE],2,colMeans(average[-1, ,drop=FALSE]))
  half <- qt(.975,18)*sqrt(18/19*colSums(deviation^2))
  data.frame(info,feature=rep(variables,length(targets)),outcome=rep(targets,each=length(variables)),
         value=average[1, ],lo=average[1, ]-half,hi=average[1, ]+half,
         split_low=apply(full,2,min),split_high=apply(full,2,max),row.names=NULL)
}
analyze_cross <- function(source,depth,examples) {
  stopifnot(identical(source$fields,cross_fields))
  estimates <- effects <- diagnostics <- prediction <- comparisons <- list()
  for (group in sort(unique(source$support$group))) {
    input <- aggregate_cross(source,group)
    n <- input$observations
    header <- data.frame(depth,group,tiles_min=min(n[,1]),tiles_max=max(n[,1]),
                        dyads_min=min(n[,2]),dyads_max=max(n[,2]))
    cov <- unlist(input$covariance,recursive=FALSE,use.names=FALSE)
    observed <- lapply(cov,function(x) diag(x[targets,targets]))
    effects[[paste(group,"unfitted")]] <- cross_intervals(data.frame(header,adjustment="unfitted"),
                                                      observed,"cross_covariance")
    for (label in names(adjustments)) {
      info <- data.frame(header,adjustment=label)
      control <- adjustments[[label]]
      fields <- c(sequence_terms,control)
      fit <- fit_cross(cov,fields)
      key <- paste(group,label)
      diagnostics[[key]] <- data.frame(info,min_eigen=fit$min_eigen,condition=fit$condition,error=fit$error)
      if (fit$error!="") next
      estimates[[key]] <- lapply(fit$slopes,function(b) b[sequence_terms, ,drop=FALSE])
      effects[[key]] <- cross_intervals(info,fit$slopes,fields)
      before <- crossed_loss(input$sums,control)
      after <- crossed_loss(input$sums,fields)
      if (before$error!="" || after$error!="") {
        reason <- if (before$error!="") before$error else after$error
        diagnostics[[paste(key,"held")]] <- data.frame(info,min_eigen=NA_real_,condition=NA_real_,
                                                      error=paste("prediction",reason))
        next
      }
      q <- Reduce("+",observed[seq(1,80,20)])/4
      residual <- colMeans(before$value/n[,1])
      diff <- colMeans((before$value-after$value)/n[,1])
      prediction[[key]] <- data.frame(info,outcome=targets,baseline=q,residual,
            sequence_improvement=diff,fraction_of_observed=ifelse(q>0,diff/q,NA_real_),
            fraction_after_adjustment=ifelse(q>0 & residual>0,diff/residual,NA_real_),row.names=NULL)
    }
    cat("Depth",depth,group,"measured on",min(n[,1]),"to",max(n[,1]),"windows\n")
  }
  for (i in seq_len(nrow(examples))) for (label in names(adjustments)) {
    a <- estimates[[paste(examples$group[i],label)]]
    b <- estimates[[paste(examples$reference[i],label)]]
    if (is.null(a) || is.null(b)) next
    info <- data.frame(depth,examples[i, ],adjustment=label,row.names=NULL)
    comparisons[[length(comparisons)+1L]] <- cross_intervals(info,Map("-",a,b),sequence_terms)
  }
  list(effects=dplyr::bind_rows(effects),fit=dplyr::bind_rows(diagnostics),
       prediction=dplyr::bind_rows(prediction),differences=dplyr::bind_rows(comparisons))
}
