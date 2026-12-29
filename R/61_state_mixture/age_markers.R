# 61_state_mixture/age_markers.R
# A published marker, a large younger/P63 ratio and a response specific
# to one normal state represent three distinct ways of selecting sites.
age_states <- list(P04P07pro=c("P04pro","P07pro"),P04P07diff=c("P04diff","P07diff"),
  P04P07mat=c("P04mat","P07mat"),P14diff="P14diff",P14mat="P14mat")
age_training <- data.frame(old=c("none","March","July"),test=c("all","July","March"))
age_offset <- .25
age_seed <- 375508L

# Break sparse-profile ties using a fresh generator at the same seed
# for every ranking. Order the chosen sites genomically before weighting.
age_tails <- function(indices,score,number=length(indices)%/%5L) {
  stopifnot(number>=30L,2*number<=length(indices),all(is.finite(score[indices])))
  random <- array_from_file(np_balance$random$default_rng(age_seed)$random(length(indices)))
  order <- order(score[indices],random,method="radix")
  list(i=sort(indices[tail(order,number)]),j=sort(indices[head(order,number)]))
}
profile_mean <- function(profile,selected) {
  if (length(selected)==1L) return(profile[,selected])
  rowMeans(profile[,selected,drop=FALSE])
}
age_residual <- function(indices,profile,selected) {
  observed <- profile_mean(profile,selected)
  target <- array_from_file(np_balance$log(array(observed+age_offset)))
  remaining <- setdiff(state_names,selected)
  x <- array_from_file(np_balance$log(profile[,remaining]+age_offset))
  design <- cbind(1,x)
  # Fit only on the eligible sites. Preserve the original SVD cut-off and
  # evaluate the fitted values before ranking residuals in that population.
  fit <- np_balance$linalg$lstsq(np_balance$ascontiguousarray(design[indices,]),
                                array(target[indices]),rcond=NULL)
  beta <- array_from_file(fit[[0L]])
  residual <- target-array_from_file(np_balance$matmul(design,array(beta)))
  stopifnot(max(abs(crossprod(design[indices,],residual[indices])))/length(indices)<1e-9)
  residual
}

# Balance in linear units after selecting on log-scale residuals.
conditional_weights <- function(profile,technical,ctrl,selected,i,j) {
  remaining <- setdiff(state_names,selected)
  ids <- c(i,j)
  x <- cbind(profile[ids,remaining],technical[ids,],
    log_P63=array_from_file(np_balance$log2(array(profile[ids,"P63mat"]+age_offset))))
  if (!is.null(ctrl)) {
    x <- cbind(x,ctrl[ids],array_from_file(np_balance$log2(array(ctrl[ids]+age_offset))))
  }
  balance_profiles(x[seq_along(i),],x[length(i)+seq_along(j),],"overlap")
}
equal_sites <- function(i,j) {
  wa <- rep(1/length(i),length(i))
  wb <- rep(1/length(j),length(j))
  list(wa=wa,wb=wb,support=data.frame(ess_a=length(i),ess_b=length(j),largest_a=max(wa),
       largest_b=max(wb),max_standardized_gap=NA_real_))
}

# Published labels use the published distal filter. The two ages in
# P4–7 reference profiles have equal weight regardless of their cell numbers.
published_sites <- function(panels,name) {
  target <- unname(type_names[age_states[[name]][1]])
  adult <- unname(type_names["P63mat"])
  d <- panels[panels$mode=="main" & panels$kind=="published",]
  i <- match(c(target,adult),d$name)
  stopifnot(!anyNA(i))
  list(i=d$ordered_ids[[i[1]]]+1L,j=d$ordered_ids[[i[2]]]+1L)
}

# Within each P63 intensity band, rank the younger relative signal.
# The bottom and top fifths use the number of sites in that band.
age_sets <- function(profile,technical,controls,indices,region,name,published) {
  selected <- age_states[[name]]
  score <- (profile_mean(profile,selected)+.5)/(profile[,"P63mat"]+.5)
  groups <- list()
  if (region=="all") groups$published <- published
  groups$rank500 <- age_tails(indices,score,500L)
  band <- findInterval(profile[,"P63mat"],c(.1,.3,1,3))
  for (k in 0:4) {
    members <- indices[band[indices]==k]
    groups[[paste0("band",k)]] <- age_tails(members,score)
  }
  result <- lapply(names(groups),function(method) {
    g <- groups[[method]]
    list(method=method,train="none",test="all",i=g$i,j=g$j,weights=equal_sites(g$i,g$j))
  })
  residual <- age_residual(indices,profile,selected)
  sets <- age_tails(indices,residual)
  for (k in seq_len(nrow(age_training))) {
    old <- age_training$old[k]
    fit <- conditional_weights(profile,technical,controls[[old]],selected,sets$i,sets$j)
    result[[length(result)+1L]] <- list(method="conditional",train=old,test=age_training$test[k],
                                         i=sets$i,j=sets$j,weights=fit)
  }
  result
}

# A distinct reference program should separate its high and low sets
# more than the other granule programs, including in the opposite series.
age_specificity <- function(name,profile,i,j,wa,wb) {
  a <- weighted_profile(wa,profile[i,state_names])
  b <- weighted_profile(wb,profile[j,state_names])
  stopifnot(min(a,b)>0)
  selected <- age_states[[name]]
  other <- setdiff(granule_states,c("P63mat",selected))
  ratio <- log2(a/b)
  h <- mean(a[selected])
  k <- mean(b[selected])
  adult <- ratio["P63mat"]
  summary <- data.frame(p63_a=a[1],p63_b=b[1],target_a=h,target_b=k,
    target_shift=log2(h/k)-adult,largest_other_gc=max(ratio[other]-adult),
    other_span=diff(range(ratio[setdiff(state_names,selected)])),
    other_gc_span=diff(range(ratio[setdiff(granule_states,selected)])),
    p14diff_shift=ratio["P14diff"]-adult,p14mat_shift=ratio["P14mat"]-adult,
    top=names(which.max(ratio)),bottom=names(which.min(ratio)),row.names=NULL)
  for (percent in c(2,5,20)) {
    fraction <- percent/100
    summary[[paste0("mix",percent)]] <- log2((1+fraction*(h/a[1]-1))/(1+fraction*(k/b[1]-1)))
  }
  list(summary=summary,signal=data.frame(state=state_names,a=a,b=b,ratio=ratio,row.names=NULL))
}
age_differences <- function(values,train,test) {
  contrasts <- list()
  compare <- function(name,assay,a,b,x,y) {
    data.frame(train=train,ref=test,assay=assay,numerator=name,
               contrast=paste(a,"minus",b),library_effect(x-y))
  }
  tests <- list(c("rank500","published"),c("rank500","conditional"),
                c("band4","band0"),c("band3","band1"))
  for (name in names(age_states)) {
    for (pair in tests) for (rule in assays) {
      a <- pair[1]
      b <- pair[2]
      key <- paste(name,pair,rule)
      contrasts[[length(contrasts)+1L]] <- compare(name,rule,a,b,values[[key[1]]],values[[key[2]]])
    }
    if (name!="P14mat") for (method in c("rank500","conditional")) {
      x <- values[[paste(name,method,"end")]]
      y <- values[[paste("P14mat",method,"end")]]
      contrasts[[length(contrasts)+1L]] <- compare(name,"end",method,"P14mat",x,y)
    }
  }
  do.call(rbind,contrasts)
}
