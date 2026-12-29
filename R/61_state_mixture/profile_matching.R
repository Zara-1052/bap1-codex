# 61_state_mixture/profile_matching.R
# Test the same site groups after balancing normal accessibility. The
# comparison to distant sites fixes the foreground. A direct comparison
# of two nominated groups reweights both.
source("61_state_mixture/entropy_balance.R")

main_tests <- c(lapply(primary_targets,function(name) c(name,"anchor")),primary_pairs[1:3])
distal_tests <- c(lapply(c("RD_gain","GD_both","LD_acloss"),function(name) c(name,"anchor")),
                   target_pairs[c(2,4,6)])
match_options <- function(kind) {
  fields <- function(train="both",classes="states",context="reference",old="none",new="all",
                     mode="main",split="11",distal=FALSE) {
    data.frame(mode=mode,split=split,train=train,test=unname(held_out[train]),classes=classes,
               context=context,control_train=old,bulk_test=new,distal=distal)
  }
  switch(kind,
    reference=rbind(fields(train=series,distal=TRUE),fields(classes="fine"),fields(context="context")),
    control=rbind(fields(train=rep(series,each=2L),context="baseline",old=c("March","July"),
                         new=c("July","March")),
                  fields(context="scaled",old=c("March","July"),new=c("July","March"))),
    sensitivity=rbind(fields(split="22"),fields(mode=c("wide","partial","buffer","distant"))),
    stop("Unknown matching study ",kind))
}
matched_members <- function(panels,mode,code) {
  d <- panels[panels$mode==mode & (panels$split==code | panels$kind=="denominator"),]
  stopifnot(!anyDuplicated(d$name))
  setNames(lapply(d$ordered_ids,function(x) x+1L),d$name)
}

# Fit the features on this comparison only. Counts from a control
# collection can be training covariates if that collection is held out of testing.
fit_sites <- function(profile,technical,controls,spec,i,j,method) {
  ids <- c(i,j)
  ctrl <- if (spec$control_train=="none") NULL else controls[[spec$control_train]][ids]
  features <- balance_features(profile[ids,],technical[ids,],ctrl,model_states(spec$classes),spec$context)
  first <- features[seq_along(i),,drop=FALSE]
  second <- features[length(i)+seq_along(j),,drop=FALSE]
  fit <- balance_profiles(first,second,method)
  fit$terms <- data.frame(term=colnames(features),before_a=colMeans(first),before_b=colMeans(second),
    after_a=as.numeric(crossprod(fit$wa,first)),after_b=as.numeric(crossprod(fit$wb,second)))
  fit
}
profile_range <- function(a,b,classes,floor=0) {
  x <- a[classes]
  y <- b[classes]
  if (any(x<=0 | y<=0)) return(NA_real_)
  if (floor>0) {
    x <- floor*a["P63mat"]+(1-floor)*x
    y <- floor*b["P63mat"]+(1-floor)*y
  }
  diff(range(log2(x/y)))
}
weighted_profile <- function(weights,profile) {
  setNames(array_from_file(np_balance$matmul(array(weights),profile)),colnames(profile))
}
profile_agreement <- function(d,i,j,wa,wb) {
  a <- weighted_profile(wa,d[i,])
  b <- weighted_profile(wb,d[j,])
  families <- list(all=state_names,granule=granule_states,ample=model_states("no_rare"),
                   fine=model_states("fine"),adult=model_states("mature"))
  extent <- vapply(families,function(x) profile_range(a,b,x),0)
  limits <- c(extent,"70"=profile_range(a,b,state_names,.7))
  list(range=limits,values=data.frame(state=names(a),a=a,b=b,row.names=NULL))
}
weighted_signal <- function(w,x) {
  array_from_file(np_balance$matmul(array(w),np_balance$ascontiguousarray(x)))
}
block_support <- function(elements,i,w) {
  block <- paste(elements$chrom[i],elements$center[i]%/%25000L)
  mass <- as.vector(rowsum(w,block,reorder=FALSE))
  c(n=length(mass),ess=1/sum(mass^2),highest=max(mass))
}

# Evaluate the same weights on a bulk assay. Removal of a chromosome
# rescales the remaining weights separately on each side, without refitting.
weighted_atac <- function(elements,values,i,j,wa,wb,test) {
  a <- weighted_signal(wa,values[i,])
  b <- weighted_signal(wb,values[j,])
  stopifnot(all(a>0),all(b>0))
  ratio <- log2(a/b)
  effect <- if (test=="all") library_effect(ratio) else single_collection(ratio,test)
  first <- block_support(elements,i,wa)
  second <- block_support(elements,j,wb)
  support <- data.frame(bins_a=first["n"],bins_b=second["n"],ess25_a=first["ess"],ess25_b=second["ess"],
                        top25_a=first["highest"],top25_b=second["highest"],row.names=NULL)
  omit <- function(chr) {
    ai <- elements$chrom[i]!=chr
    bj <- elements$chrom[j]!=chr
    if (sum(wa[ai])<1e-8 || sum(wb[bj])<1e-8) return(NA_real_)
    aa <- as.vector(crossprod(wa[ai],values[i[ai],,drop=FALSE]))/sum(wa[ai])
    bb <- as.vector(crossprod(wb[bj],values[j[bj],,drop=FALSE]))/sum(wb[bj])
    if (min(aa,bb)<=0) return(NA_real_)
    z <- log2(aa/bb)
    keep <- if (test=="all") rep(TRUE,12L) else batch==test
    mean(z[keep & mutant])-mean(z[keep & !mutant])
  }
  omitted <- vapply(autosomes,omit,0)
  chr <- if (all(is.finite(omitted))) chromosome_interval(effect$effect,omitted) else {
    data.frame(chr_se=NA_real_,chr_lo=NA_real_,chr_hi=NA_real_,omit_min=NA_real_,omit_max=NA_real_)
  }
  list(a=a,b=b,summary=data.frame(effect,support,chr))
}
