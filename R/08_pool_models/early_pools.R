# 08_pool_models/early_pools.R
# Return effects and equivalence p-values for one vector of eight
# pool measurements. Compare mutant to control in the same stratum.
# The t interval and tests use four differences, hence three df.
paired_mean <- function(y) {
  stopifnot(length(y)==8,all(is.finite(y)))
  z <- unname(y[5:8]-y[1:4])
  effect <- mean(z)
  se <- sd(z)/2
  half <- qt(.975,3)*se
  out <- data.frame(control=mean(y[1:4]),mutant=mean(y[5:8]),delta=effect,lo=effect-half,hi=effect+half,
                   se,df=3,min_pair=min(z),max_pair=max(z),F1=z[1],F2=z[2],M1=z[3],M2=z[4])
  for (margin in c(.5,1,2)) {
    below <- pt((effect-margin)/se,3)
    above <- pt((effect+margin)/se,3,lower.tail=FALSE)
    out[[paste0("inside_",margin,"_p")]] <- max(above,below)
  }
  out
}

# Read-weighted percentages within one gene. The total includes
# unresolved modified reads. Filter the share of H among typed reads
# separately before any averaging over genes.
pooled_counts <- function(x,sample_ids) {
  block <- function(mark) {
    counts <- as.matrix(x[paste0(sample_ids,"_",mark)])
    colnames(counts) <- sample_ids
    counts
  }
  m <- block("mc")
  h <- block("hmc")
  modified <- block("modc")
  n <- block("total_c")
  stopifnot(all(n>0),all(m+h<=modified),all(modified<=n))
  share <- matrix(NA_real_,nrow(m),ncol(m),dimnames=dimnames(m))
  enough <- m+h>0
  share[enough] <- h[enough]/(m+h)[enough]
  pass <- rowSums(m+h>=10 & (m+h)/n>=.2)==8L
  list(rates=list(mc=m/n,hmc=h/n,modc=modified/n,share=share,unknown=(modified-m-h)/n),
       typed=m+h,depth=n,share_ok=pass)
}

# Equal weight to genes after calculating each pool's fraction. Each
# observation in the difference row first subtracts the low fifth from
# the high fifth in the same library.
compare_groups <- function(members,measurements,pools,panel) {
  effects <- levels <- list()
  for (mark in names(measurements$rates)) {
    rate <- measurements$rates[[mark]]
    allow <- if (mark=="share") measurements$share_ok else rep(TRUE,nrow(members))
    average <- list()
    for (group in 1:5) {
      selected <- members$group==group & allow
      stopifnot(any(selected),all(is.finite(rate[selected,])))
      key <- data.frame(panel,mark,group=as.character(group),n=sum(selected),
                  reverse=sum(members$reverse[selected]),retain=sum(members$retain[selected]))
      y <- 100*colMeans(rate[selected,,drop=FALSE])
      average[[group]] <- y
      effects[[paste(mark,group)]] <- data.frame(key,paired_mean(y))
      levels[[paste(mark,group)]] <- data.frame(key,pools[c("sample_id","condition","sex","batch")],
                                               level=unname(y))
    }
    effects[[paste(mark,"difference")]] <- data.frame(panel,mark,group="difference",
                               paired_mean(average[[5]]-average[[1]]))
  }
  list(effects=dplyr::bind_rows(effects),pools=dplyr::bind_rows(levels))
}
