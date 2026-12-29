# 53_sequence/sequence_effects.R
# A fit is a matrix of terms by library outcomes. Keep full-genome and
# 19 omissions on the same axes, retaining each screen until the last step.
source("53_sequence/within_window.R")
source("45_acquisition/genomic_intervals.R")
identity_terms <- c("source","version","spec","group")
pair_names <- c("F1","F2","M1","M2")
read_moment_panel <- function(stage,root="53_sequence") {
  pieces <- lapply(autosomes,function(chr) readRDS(file.path(root,stage,paste0(chr,".rds"))))
  info <- dplyr::bind_rows(lapply(pieces,"[[","meta"))
  values <- unlist(lapply(pieces,"[[","matrices"),recursive=FALSE,use.names=FALSE)
  stopifnot(length(values)==nrow(info),!anyDuplicated(info[c(identity_terms,"split","chrom")]))
  key <- do.call(paste,info[identity_terms])
  sets <- split(seq_len(nrow(info)),factor(key,levels=unique(key)))
  list(info=info,values=values,sets=sets)
}
# For an absent chromosome subtract zero. Counts refer to the smallest
# and largest complete screen, before a chromosome is left out.
omit_chromosomes <- function(panel,rows) {
  meta <- panel$info[rows, ]
  values <- panel$values[rows]
  keys <- split(seq_len(nrow(meta)),meta$split)
  matrices <- lapply(keys,function(i) {
    index <- match(autosomes,meta$chrom[i])
    full <- Reduce("+",values[i])
    omitted <- lapply(index,function(k) if (is.na(k)) full else full-values[[i[k]]])
    c(list(full=full),setNames(omitted,autosomes))
  })
  support <- t(vapply(keys,function(i) colSums(meta[i,c("tiles","dyads","cells")]),numeric(3)))
  prefix <- data.frame(meta[1,identity_terms],tiles_min=min(support[,1]),dyads_min=min(support[,2]),
             cells_min=min(support[,3]),tiles_max=max(support[,1]),dyads_max=max(support[,2]),
             cells_max=max(support[,3]),row.names=NULL)
  profiles <- names(keys)
  mass <- unlist(lapply(matrices,function(m) vapply(m,function(x) x[10,10],0)))
  complete <- identical(profiles,"00") || identical(profiles,age_screens)
  list(prefix=prefix,matrices=matrices,adequate=complete && prefix$cells_min>=200 && min(mass)>=40,
       enough_cells=complete && prefix$cells_min>=200,min_mass=min(mass))
}
# All fits use the same term set within a comparison, including omissions.
# Array order is model term, observed value, omission, then screen.
coefficient_array <- function(m,short=FALSE) {
  drop <- if (m$prefix$version=="no_extra") "extra_cg" else character()
  models <- if (short) setdiff(names(model_terms),"substrates") else names(model_terms)
  first <- fit_moments(m$matrices[[1]][[1]],models,drop)
  out <- array(NA_real_,c(dim(first),20L,length(m$matrices)),
                 dimnames=c(dimnames(first),list(c("full",autosomes),names(m$matrices))))
  for (i in seq_along(m$matrices)) for (j in 1:20) {
    z <- fit_moments(m$matrices[[i]][[j]],models,drop)
    stopifnot(identical(rownames(z),rownames(first)))
    out[, ,j,i] <- z
  }
  out
}
# Rows of this matrix are term-outcome combinations. Its columns are
# the full estimate and the 19 deletions. The estimate is the mean over
# screens. The range instead records their separate complete estimates.
genomic_ranges <- function(a) {
  n <- dim(a)[1]*dim(a)[2]
  y <- matrix(rowMeans(a,dims=3),nrow=n)
  all <- matrix(a[, ,1, ,drop=FALSE],nrow=n)
  omit <- y[,-1,drop=FALSE]
  span <- qt(.975,18)*sqrt(18/19*rowSums((omit-rowMeans(omit))^2))
  data.frame(value=y[,1],lo=y[,1]-span,hi=y[,1]+span,
      split_low=do.call(pmin,as.data.frame(all)),split_high=do.call(pmax,as.data.frame(all)))
}
# Named columns are preserved for individual paired effects. Two uses
# of a pair in different selections have already been averaged.
coefficient_table <- function(prefix,z,effect,outcome,pairs=NULL) {
  stopifnot(length(effect)==dim(z)[2],length(outcome)==length(effect),dim(z)[3]==20L)
  labels <- do.call(rbind,strsplit(dimnames(z)[[1]]," ",fixed=TRUE))
  fields <- data.frame(model=labels[,1],feature=labels[,2],effect=rep(effect,each=nrow(labels)),
                  outcome=rep(outcome,each=nrow(labels)))
  estimates <- genomic_ranges(z)
  if (!is.null(pairs)) {
    pooled <- matrix(pairs,ncol=4,dimnames=list(NULL,pair_names))
    center <- rowMeans(pooled)
    stopifnot(max(abs(estimates$value-center))<1e-8)
    span <- qt(.975,3)*sqrt(rowSums((pooled-center)^2)/3)/2
    estimates <- data.frame(estimates,pool_lo=estimates$value-span,pool_hi=estimates$value+span,pooled)
  }
  result <- data.frame(fields,estimates,prefix,row.names=NULL)
  # Earlier text rows iterate terms first, then the individual responses.
  order <- as.vector(t(matrix(seq_len(nrow(result)),nrow=nrow(labels))))
  result[order, ]
}
# Four input matrices contain all five outcomes for the same libraries.
# Genotype effects are mutant minus control and age differences are
# adult minus P12. Keep direct contrasts within each chromosome omission.
combine_ages <- function(tables) {
  u <- tables[[1]]
  v <- tables[[2]]
  x <- tables[[3]]
  y <- tables[[4]]
  for (a in tables)
    stopifnot(max(abs(a[,1]-a[,2]-a[,3]-a[,4]))<1e-6)
  cbind(u,v,x,y,v-u,y-x,x-u,y-v,(y-x)-(v-u))
}
# Translate one screen's selection to the libraries used for evaluation.
# A 00 group has no selection on DNA. Each of its four pools per state
# contributes once, whereas the held-out pairs recur twice over four screens.
lab_comparisons <- function(coef,pools) {
  terms <- dimnames(coef)[[1]]
  ns <- dim(coef)[4]
  stopifnot(dim(coef)[2]==80L,ns %in% c(1L,4L))
  z <- array(0,c(length(terms),45L,20L,ns),dimnames=list(terms,NULL,NULL,dimnames(coef)[[4]]))
  by <- array(0,c(length(terms),5,4,4))
  uses <- matrix(0L,4,4)
  for (i in seq_len(ns)) {
    ids <- if (ns==1L) matrix(1:16,4,4,byrow=TRUE) else
                age_roles(age_folds$early[i],age_folds$late[i],pools)$test
    for (omit in 1:20) {
      values <- array(coef[, ,omit,i],c(length(terms),5,16))
      state <- list()
      for (k in 1:4) {
        state[[k]] <- rowMeans(values[, ,ids[k, ],drop=FALSE],dims=2)
        if (omit==1L) for (j in ids[k, ]) {
          pair <- 1L+(j-1L)%%4L
          by[, ,k,pair] <- by[, ,k,pair]+values[, ,j]
          uses[k,pair] <- uses[k,pair]+1L
        }
      }
      z[, ,omit,i] <- combine_ages(state)
    }
  }
  stopifnot(all(uses==if (ns==1) 1L else 2L))
  paired <- array(0,c(length(terms),45,4))
  for (p in 1:4) paired[, ,p] <- combine_ages(lapply(1:4,function(k) by[, ,k,p]/uses[k,p]))
  list(contrasts=z,pairs=paired)
}
# A single proportional pace would rescale every within-window slope
# by the ratio of mean developmental shifts. Re-estimate that ratio
# for each screen and deletion. Require at least eight points in normal
# total change in each, avoiding a near-zero denominator.
report_lab <- function(prefix,coefficient,pools) {
  fit <- lab_comparisons(coefficient,pools)
  z <- fit$contrasts
  labels <- c(stage_names,"P12","adult","normal","mut_age","interaction")
  result <- coefficient_table(prefix,z,rep(labels,each=5),rep(lab_channels,9),fit$pairs)
  pace <- NULL
  if (grepl("^(gain|loss)",prefix$group) && min(abs(z[1,31, , ]))>=8) {
    ratio <- z[1,36, , ,drop=FALSE]/z[1,31, , ,drop=FALSE]
    scaled <- sweep(z[,31:35, , ,drop=FALSE],3:4,matrix(ratio,nrow=20),"*")
    residual <- z[,36:40, , ,drop=FALSE]-scaled
    stopifnot(max(abs(residual[1,1, , ]))<1e-9)
    pace <- coefficient_table(prefix,residual,rep("residual",5),lab_channels)
    ranges <- genomic_ranges(ratio)
    pace[paste0("pace_",names(ranges))] <- lapply(ranges,function(v) rep(v,nrow(pace)))
  }
  list(effects=result,pace=pace)
}
# Keep unsupported comparisons as rows with a reason. For every accepted
# model return the measured coefficients and the same collection of terms
# for use in contrasts. The larger public data sets can omit storage of fits.
analyze_panel <- function(panel,pools,short=FALSE,retain=FALSE) {
  results <- failed <- pace <- observed <- fitted <- list()
  for (id in names(panel$sets)) {
    m <- omit_chromosomes(panel,panel$sets[[id]])
    if (!m$adequate) {
      failed[[id]] <- data.frame(m$prefix,reason="fewer than 200 cells, missing split or fewer than 40 on deletion")
      next
    }
    b <- coefficient_array(m,short)
    if (retain) fitted[[id]] <- list(prefix=m$prefix,coefficient=b)
    if (m$prefix$source=="lab") {
      fit <- report_lab(m$prefix,b,pools)
      pace[[id]] <- fit$pace
    } else {
      fit <- report_public(m$prefix,b)
      observed[[id]] <- fit$observed
    }
    results[[id]] <- fit$effects
  }
  insufficient <- dplyr::bind_rows(failed)
  if (!nrow(insufficient)) insufficient <- data.frame(m$prefix[0, ],reason=character())
  list(support=panel$info,effects=dplyr::bind_rows(results),pace=dplyr::bind_rows(pace),
       observed=dplyr::bind_rows(observed),unsupported=insufficient,fitted=fitted)
}
save_estimates <- function(x,stage,tables="53_sequence/tables") {
  for (label in c("support","effects","pace","observed","unsupported")) {
    data <- x[[label]]
    if (!nrow(data) && label!="unsupported") next
    ext <- if (label=="unsupported") ".tsv" else ".tsv.gz"
    path <- file.path(tables,paste0(stage,"_",label,ext))
    write_precise(data,path)
    cat(nrow(data),"rows in",path,"\n")
  }
}
