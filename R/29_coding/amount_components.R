# 29_coding/amount_components.R
# Resolve genotype differences in the pooled high/low signal ratio
# into within-gene redistribution and changing gene amounts.
source("29_coding/gene_influence.R")
amount_metrics <- c("total","within","amount","fixed_fraction","unweighted_fraction")

# Each arm is an amount, not a percentage. Summing arms gives
# total gene mass in a library. Normalize across genes for alpha and
# within each gene for the fraction on the high side.
amount_components <- function(arms,weights,zero="carry",by_gene=FALSE) {
  high <- arms[,1L,]
  low <- arms[,2L,]
  stopifnot(all(is.finite(arms)),min(arms)>=0,min(weights)>0,length(weights)==nrow(high),
            min(colSums(high))>0,min(colSums(low))>0,ncol(high)%%2L==0L)
  mass <- high+low
  alpha <- sweep(mass,2L,colSums(mass),"/")
  observed <- high/mass
  observed[mass==0] <- .5
  fraction <- colSums(alpha*observed)
  stopifnot(min(fraction)>0,max(fraction)<1)
  odds <- log2(fraction/(1-fraction))
  stopifnot(max(abs(odds-log2(colSums(high)/colSums(low))))<1e-9)
  w <- weights/sum(weights)
  n <- ncol(high)%/%2L
  pairs <- data.table(control=rep(seq_len(n),each=n),mutant=rep(n+seq_len(n),times=n))
  contributions <- matrix(0,nrow=nrow(high),ncol=3L)
  metrics <- matrix(0,nrow=nrow(pairs),ncol=length(amount_metrics),dimnames=list(NULL,amount_metrics))
  for (i in seq_len(nrow(pairs))) {
    c <- pairs$control[i]
    m <- pairs$mutant[i]
    p0 <- observed[,c]
    p1 <- observed[,m]
    # If a library has no signal at this gene, carry the measured
    # fraction across from its counterpart or retain half by convention.
    if (zero=="carry") {
      p0[mass[,c]==0] <- p1[mass[,c]==0]
      p1[mass[,m]==0] <- p0[mass[,m]==0]
    } else stopifnot(zero=="half")
    change <- odds[m]-odds[c]
    step <- fraction[m]-fraction[c]
    slope <- if (abs(step)>1e-9) change/step else 1/(log(2)*fraction[c]*(1-fraction[c]))
    inside <- slope*(alpha[,c]+alpha[,m])/2*(p1-p0)
    quantity <- slope*(alpha[,m]-alpha[,c])/2*(p1+p0)
    stopifnot(abs(change-sum(inside)-sum(quantity))<1e-8)
    metrics[i,] <- c(change,sum(inside),sum(quantity),100*sum(w*(p1-p0)),100*mean(p1-p0))
    if (by_gene) contributions <- contributions+cbind(inside,quantity,100*(p1-p0))
  }
  stopifnot(abs(mean(metrics[,"total"])-mean(odds[n+seq_len(n)]-odds[seq_len(n)]))<1e-9)
  # Preserve zero-based sample numbers in the archived handoff.
  pairs[,c("control","mutant"):=list(control-1L,mutant-1L)]
  list(values=cbind(pairs,as.data.table(metrics)),terms=if (by_gene) contributions/nrow(pairs) else NULL)
}

# For a retained subset, recompute the fraction after dropping one
# chromosome. The cross of all sample pairs describes the original
# difference in means. Omitting one sample drops all its pairs.
amount_summary <- function(genes,arms,samples,zero="carry",subset="all") {
  mass <- arms[,1L,]+arms[,2L,]
  take <- switch(subset,all=rep(TRUE,nrow(genes)),observed=rowSums(mass==0)==0,
                 no_me3=!genes$adult_ever_any,stop("Unknown gene subset ",subset))
  q <- genes[take]
  y <- arms[take,,,drop=FALSE]
  stopifnot(nrow(q)>=100L,nrow(samples)==dim(y)[3])
  observed <- amount_components(y,q$mass,zero,TRUE)
  crossed <- observed$values
  terms <- observed$terms
  center <- colMeans(crossed[,amount_metrics,with=FALSE])
  omitted <- t(vapply(seq_len(nrow(samples))-1L,function(j) {
    colMeans(crossed[control!=j & mutant!=j,amount_metrics,with=FALSE])
  },numeric(length(amount_metrics))))
  jack <- t(vapply(autos,function(chr) {
    keep <- q$chrom!=chr
    x <- amount_components(y[keep,,,drop=FALSE],q$mass[keep],zero)$values
    colMeans(x[,amount_metrics,with=FALSE])
  },numeric(length(amount_metrics))))
  stopifnot(all(is.finite(jack)))
  support <- data.table(genes=nrow(q),initial_mass=sum(q$mass),
            any_zero=sum(rowSums(mass[take,,drop=FALSE]==0)>0),n_control=nrow(samples)%/%2L,
            n_mutant=nrow(samples)%/%2L)
  point <- data.table(id=q$id,contribution_within=terms[,1L],contribution_amount=terms[,2L],
                      gene_fraction_pp=terms[,3L])
  crossed[,c("sample_control","sample_mutant"):=list(samples$key[control+1L],samples$key[mutant+1L])]
  list(stats=list(support=support,center=center,omit=omitted,jack=jack),point=point,samples=crossed)
}
amount_records <- function(tags,stats) {
  n <- nrow(stats$jack)
  rbindlist(lapply(seq_along(amount_metrics),function(j) {
    drops <- stats$jack[,j]
    half <- qt(.975,n-1L)*sqrt((n-1L)/n*sum((drops-mean(drops))^2))
    value <- stats$center[j]
    cbind(tags,data.table(metric=amount_metrics[j]),stats$support,
        data.table(estimate=value,chr_lo=value-half,chr_hi=value+half,
            sample_min=min(stats$omit[,j]),sample_max=max(stats$omit[,j])))
  }))
}

