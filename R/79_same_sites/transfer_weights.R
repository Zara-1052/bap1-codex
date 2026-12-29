# 79_same_sites/transfer_weights.R
# The entire-window comparison and strand comparison are distinct
# estimates even when they use the same loci. The latter gives each
# eligible CpG in a represented window equal weight within that window.
source("79_same_sites/linked_sites.R")
# First identify the common dyads, then divide each window mass over
# just those dyads. In the raw analysis all eligible positions have
# equal mass, so its retained window mass is a diagnostic only.
distribute_mass <- function(dyads,mass,raw=FALSE,strong=FALSE) {
  at <- dyads$site+1L
  has <- !is.na(at) & mass[at]>0
  selected <- dyads$eligible & has
  if (strong) selected <- selected & abs(dyads$A)>=2
  index <- which(selected)
  present <- at[index]
  count <- tabulate(present,nbins=length(mass))
  base <- mass[count>0]
  weights <- if (raw) rep(1/length(index),length(index)) else mass[present]/count[present]
  if (!raw) {
    recovered <- rowsum(weights,present)[,1]
    stopifnot(max(abs(recovered-base))<1e-12)
  }
  stopifnot(length(index)>0,all(weights>0),all(dyads$panel_index[index]==index-1L))
  list(index=index,count=count,weight=weights,
       support=data.frame(sites=length(index),windows=length(base),original_windows=sum(mass>0),
                    mass=sum(base),retained_window_ess=sum(base)^2/sum(base^2)))
}
# Equal-strand means and oriented gaps retain their original percentage
# point scale. P12 here describes controls held out of the same screen.
adult_measurements <- function(data,i,job) {
  control <- job$test[3]
  mutant <- job$test[4]
  early <- job$test[1]
  observed <- list()
  for (field in c("T","M","H","EM")) {
    measure <- function(id) if (field=="EM") data$em[i,id-8L, ] else data$value[i,id, ,field]
    c0 <- measure(control)
    observed[[paste0(field,"_ctrl")]] <- c0
    observed[[paste0(field,"_d")]] <- measure(mutant)-c0
  }
  observed$P12_T_ctrl <- data$value[i,early, ,"T"]
  observed$P12_H_ctrl <- data$value[i,early, ,"H"]
  observed
}

# Weighted QR for all sites, direct favored-side measurements for the
# strong subset. Zero weight on the omitted autosome leaves the set of
# selected sites fixed and changes the fitted covariate effects.
fit_transfer <- function(observed,x,chrom,weight,strong=FALSE) {
  means <- gaps <- list()
  for (name in names(observed)) {
    value <- observed[[name]]
    average <- rowMeans(value)
    difference <- value[,1]-value[,2]
    means[[paste0(name,"_mean")]] <- average
    if (strong) {
      stopifnot(all(abs(x[,"A"])>=2))
      signed <- sign(x[,"A"])*difference
      means[[paste0(name,"_gap")]] <- signed
      means[[paste0(name,"_fav")]] <- average+signed/2
      means[[paste0(name,"_other")]] <- average-signed/2
    } else gaps[[paste0(name,"_slope")]] <- difference
  }
  amount <- do.call(cbind,means)
  response <- do.call(cbind,gaps)
  stopifnot(all(is.finite(amount)),all(is.finite(x)),all(weight>0))
  result <- lapply(0:19,function(drop) {
    w <- weight*(chrom!=drop)
    stopifnot(sum(w)>0)
    estimate <- colSums(amount*w)/sum(w)
    if (strong) return(estimate)
    model <- lm.fit(x*sqrt(w),response*sqrt(w))
    if (model$rank!=ncol(x)) stop("Rank loss after omission ",drop)
    c(estimate,model$coefficients["A", ])
  })
  y <- do.call(rbind,result)
  rownames(y) <- c("full",autosomes)
  stopifnot(all(is.finite(y)))
  y
}

# Eight paired assignments, two observations of each physical adult pair.
# The P12 control diagnostics deliberately use the adult assignment key.
summarize_transfer <- function(profiles,mode,arm,label,jobs) {
  key <- paste(mode,arm,label)
  matrices <- lapply(profiles,"[[",key)
  stopifnot(identical(names(matrices),names(jobs)),length(matrices)==8L)
  avg <- Reduce("+",matrices)/8
  values <- do.call(rbind,lapply(matrices,function(y) y[1, ,drop=FALSE]))
  pair <- vapply(jobs,function(job) paste0(job$sex,3L-job$adult),"")
  per <- rowsum(values,pair)[same_pairs, ]/2
  stopifnot(all(table(pair)==2),max(abs(colMeans(per)-avg[1, ]))<1e-8)
  estimate <- genomic_interval(avg)
  data.frame(mode,arm,label,item=estimate$measure,estimate[c("value","lo","hi")],t(per),row.names=NULL)
}
