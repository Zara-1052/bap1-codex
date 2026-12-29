# 59_cerebellar_dnmt/matched_samples.R
# At one omission retain the same total mass in each stratum for
# all requested groups and all four libraries. Use every observation
# within the stratum to estimate its mean. No random thinning.
source("59_cerebellar_dnmt/balanced_coverage.R")
balance_groups <- function() {
  regions <- lapply(seq_len(nrow(dnmt_contrasts)),function(j) dnmt_contrasts[j,])
  list(level=regions,motif=list("gain","stable","loss",c("gain","stable"),c("gain","loss")))
}
common_weights <- function(hist,kind,scores) {
  n <- do.call(cbind,lapply(hist,function(x) x[,"n"]))
  lowest <- apply(n,1,min)
  if (kind=="level") {
    i <- which(lowest>0L)
    return(data.frame(first=i,second=NA_integer_,mass=lowest[i]))
  }
  # Canonical word is the lexically earlier orientation of a
  # nonpalindromic pair. Drop the 64 self-complementary words.
  positive <- which(scores$code<scores$comp)
  negative <- scores$comp[positive]+1L
  stopifnot(length(positive)==2016L,all(scores$comp[negative]+1L==positive))
  w <- pmin(lowest[positive],lowest[negative])
  keep <- w>0
  data.frame(first=positive[keep],second=negative[keep],mass=w[keep])
}
# Effective sample size is (sum w)^2 / sum(w^2 / n) with w the
# total weight assigned to each cell and n its observed size.
matched_size <- function(n,keep,w) {
  c(available=sum(n),included=sum(n[keep]),mass=sum(w),
    effective=sum(w)^2/sum(w^2/n[keep]))
}
level_estimates <- function(data,bins) {
  i <- bins$first
  w <- bins$mass
  n <- data[,"n"]
  avg <- data[i,matching_terms,drop=FALSE]/n[i]
  means <- colSums(avg*w)/sum(w)
  list(values=c(means,T_residual=unname(means["T"]-means["He_placed"])),
       size=c(matched_size(n,i,w),strata=length(w)))
}
# Fit weighted differences between opposite orientations without
# an intercept. These two orientations can come from distinct sites.
motif_estimates <- function(data,bins,scores,threshold) {
  left <- bins$first
  right <- bins$second
  n <- data[,"n"]
  w <- bins$mass
  fields <- c(matching_terms,"centered")
  high <- data[left,fields,drop=FALSE]/n[left]
  low <- data[right,fields,drop=FALSE]/n[right]
  mean <- colSums((high+low)*w)/(2*sum(w))
  x <- as.matrix(scores[left,c("A","B","TM","D1")])
  y <- high-low
  xx <- crossprod(x,x*w)
  if (kappa(xx,exact=TRUE)>=1e4) stop("Weak weighted word design")
  beta <- solve(xx,crossprod(x,y*w))
  a_reference <- beta["A","He_placed"]-beta["A","He_dyad"]
  values <- c(mean[matching_terms],T_residual=unname(mean["T"]-mean["He_placed"]),
      A_raw=beta["A","T"],A=beta["A","centered"],A_reference=a_reference,
      A_net=beta["A","centered"]-a_reference)
  size <- c(matched_size(n,c(left,right),c(w,w)),strata=length(w))
  direction <- sign(x[,"A"])
  aligned <- direction*x[,"TM"]
  for (name in dnmt_classes) {
    keep <- abs(x[,"A"])>=1 & (if (name=="aligned") aligned>=.5 else aligned<= -.5)
    mass <- sum(w[keep])
    size[paste0(name,"_mass_per_side")] <- mass
    if (mass<threshold) next
    delta <- colSums(y[keep,,drop=FALSE]*(direction[keep]*w[keep]))/mass
    values[name] <- delta["centered"]
    values[paste0(name,"_raw")] <- delta["T"]
    values[paste0(name,"_reference")] <- delta["He_placed"]-delta["He_dyad"]
  }
  list(values=values,size=size)
}
# Return library-by-measure matrices and bin identities for each
# omission. Keep support for the full genome even if a later omission
# makes the class-specific estimate ineligible.
match_screen <- function(blocks,kind,groups,screen,scores,threshold) {
  rows <- data.frame(group=rep(groups,each=4L),sample=rep(dnmt_names[1:4],length(groups)))
  keys <- paste(kind,rows$group,screen,rep(1:4,length(groups)))
  hist <- lapply(blocks,function(x) x[keys])
  total <- lapply(seq_along(keys),function(i) Reduce("+",lapply(hist,"[[",i)))
  values <- strata <- list()
  sizes <- NULL
  for (omit in 0:19) {
    counts <- if (omit==0L) total else Map("-",total,hist[[omit]])
    weight <- common_weights(counts,kind,scores)
    strata[[omit+1L]] <- weight
    if (sum(weight$mass)<threshold) next
    estimates <- if (kind=="level") lapply(counts,level_estimates,bins=weight) else
           lapply(counts,motif_estimates,bins=weight,scores=scores,threshold=threshold)
    values[[omit+1L]] <- do.call(rbind,lapply(estimates,"[[","values"))
    if (omit==0L) {
      support <- do.call(rbind,lapply(estimates,"[[","size"))
      sizes <- data.frame(method=kind,match=paste(groups,collapse="_vs_"),screen,rows,support,row.names=NULL)
    }
  }
  list(weights=strata,values=values,coverage=sizes)
}
