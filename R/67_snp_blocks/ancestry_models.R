# 67_snp_blocks/ancestry_models.R
# Assign one dosage path per chromosome. Doses 0, 1 and 2 mean zero,
# one or two copies of a non-B6 haplotype. The donor identity is fitted
# separately using all callable variants. Chromosome-specific offsets
# can be subtracted from every candidate log-likelihood without changing
# the maximum scoring path.
dosage_path <- function(likelihood,penalty=40) {
  n <- nrow(likelihood)
  score <- likelihood[1,]
  previous <- matrix(NA_integer_,n,3L)
  if (n>1L) for (i in 2:n) {
    best <- which.max(score)
    switch <- score[best]-penalty
    # Strict improvement preserves the old state at a tie.
    previous[i,] <- ifelse(switch>score,best,1:3)
    score <- pmax(switch,score)+likelihood[i,]
  }
  path <- integer(n)
  path[n] <- which.max(score)
  if (n>1L) for (i in n:2) path[i-1L] <- previous[i,path[i]]
  path-1L
}

# Group the (capped) ALT and total counts within 1 Mb windows by
# membership in the classical strains. No imputed depths enter here.
window_patterns <- function(sites,counts,sub_strains,cap=10) {
  i <- counts$index
  used <- !sites$labN[i] & !sites$refsus[i] & sites$n_classical[i]>0L
  total <- counts$alt+counts$ref
  keep <- used & total>0L
  selected <- i[keep]
  scale <- pmin(1,cap/total[keep])
  data <- data.table::data.table(ci=sites$ci[selected],mb=sites$pos0[selected]%/%1000000L,
       pattern=bitwAnd(sites$mask[selected],bitwNot(sum(sub_strains))),
       alt=counts$alt[keep]*scale,n=total[keep]*scale)
  # Use observed patterns only. Each site contributes once to a
  # particular donor pattern even when several strains carry its ALT.
  groups <- data[,list(alt=sum(alt),n=sum(n)),keyby=list(ci,mb,pattern)]
  as.data.frame(groups)
}

# Build B6, heterozygous and homozygous donor hypotheses, followed
# by all pairs of different classical donor strains in panel order.
donor_design <- function(patterns,bits) {
  carrier <- vapply(bits,function(bit) as.numeric(bitwAnd(patterns,bit)>0L),numeric(length(patterns)))
  if (length(patterns)==1L) carrier <- matrix(carrier,nrow=1L,dimnames=list(NULL,names(bits)))
  pairs <- combn(names(bits),2L)
  two <- (carrier[,pairs[1,],drop=FALSE]+carrier[,pairs[2,],drop=FALSE])/2
  dosage <- cbind(0,carrier/2,carrier,two)
  donors <- c("",names(bits),names(bits),paste(pairs[1,],pairs[2,],sep="/"))
  kind <- c("B6",rep("het",length(bits)),rep("hom",length(bits)),rep("het",ncol(pairs)))
  colnames(dosage) <- ifelse(kind=="B6","B6",paste(kind,donors,sep=":"))
  list(dosage=dosage,donors=donors,kind=kind,n=rowSums(carrier))
}
# Per-pattern binomial log-likelihood without constants. Sum in input
# row order over observed windows, processing one hypothesis at a time.
window_likelihood <- function(patterns,windows,probabilities,idx) {
  vapply(seq_len(ncol(probabilities)),function(i) {
    p <- probabilities[idx,i]
    value <- patterns$alt*log(p)+(patterns$n-patterns$alt)*log1p(-p)
    rowsum(value,windows,reorder=FALSE)[,1]
  },numeric(max(windows)))
}
# Preserve the two updates to eps. The last donor model uses the
# FIRST update, while the dosage recurrence uses the SECOND update.
fit_ancestry <- function(data,bits,penalty=40,kmin=6L) {
  patterns <- unique(data$pattern)
  model <- donor_design(patterns,bits)
  index <- match(data$pattern,patterns)
  window <- data.table::rleid(data$ci,data$mb)
  windows <- data[!duplicated(window),c("ci","mb")]
  k <- model$n[index]
  error <- .002
  for (pass in 1:2) {
    p <- error+(1-2*error)*model$dosage
    ll <- window_likelihood(data,window,p,index)
    best <- max.col(ll,ties.method="first")
    gain <- ll[cbind(seq_len(nrow(ll)),best)]-ll[,1]
    low <- gain[window]<5
    error <- max(1e-4,sum(data$alt[low])/max(sum(data$n[low]),1))
  }
  # Donor assignment is the within-class maximum of the second fit.
  choices <- lapply(c("het","hom"),function(kind) {
    cols <- which(model$kind==kind)
    cols[max.col(ll[,cols,drop=FALSE],ties.method="first")]
  })
  shared <- k>=kmin
  q <- k/length(bits)
  dose_data <- data
  dose_data[!shared,c("alt","n")] <- 0
  p <- error+(1-2*error)*outer(q,c(0,.5,1))
  LL <- window_likelihood(dose_data,window,p,seq_along(window))
  dose <- integer(nrow(windows))
  for (chr in unique(windows$ci)) {
    i <- which(windows$ci==chr)
    dose[i] <- dosage_path(LL[i,,drop=FALSE],penalty)
  }
  selected <- ifelse(dose==0,1L,ifelse(dose==1,choices[[1]],choices[[2]]))
  donor <- model$donors[selected]
  mask <- vapply(unique(donor),function(x) {
    if (x=="") return(0L)
    as.integer(sum(bits[strsplit(x,"/",fixed=TRUE)[[1]]]))
  },0L)
  at_donor <- bitwAnd(data$pattern,mask[match(donor,unique(donor))][window])!=0L
  total <- function(z) as.numeric(rowsum(z,window,reorder=FALSE)[,1])
  donor_total <- total(data$n*at_donor)
  combined_depth <- total(data$n)
  shared_depth <- total(dose_data$n)
  no_donor <- dose==0L
  windows$state <- c("B6","het","hom")[dose+1L]
  windows$dose <- dose
  windows$donor <- ifelse(no_donor,NA_character_,donor)
  windows$window_best <- colnames(model$dosage)[best]
  windows$window_gain_vs_B6 <- gain
  windows$state_gain_vs_B6 <- LL[cbind(seq_len(nrow(LL)),dose+1L)]-LL[,1]
  windows$het_vs_B6 <- LL[,2]-LL[,1]
  windows$hom_vs_het <- LL[,3]-LL[,2]
  windows$alt_frac_donor_sites <- ifelse(no_donor,NA_real_,total(data$alt*at_donor)/pmax(donor_total,1e-9))
  windows$reads_donor_sites <- ifelse(no_donor,NA_real_,donor_total)
  windows$reads_all_sites <- combined_depth
  windows$alt_all_sites <- total(data$alt)
  windows$offdonor_alt <- ifelse(no_donor,NA_real_,total(data$alt*!at_donor))
  windows$offdonor_reads <- ifelse(no_donor,NA_real_,total(data$n*!at_donor))
  windows$eps <- error
  windows$shared_site_reads <- shared_depth
  windows$shared_site_alt_frac <- total(dose_data$alt)/pmax(shared_depth,1e-9)
  windows
}

# Join adjacent records in the observed order. The original model
# bridges missing windows, so n_windows can be smaller than genomic
# span. This aggregation does not increase the measured depth.
collapse_region <- function(d) {
  with(d,{
    by_donor <- tapply(reads_donor_sites,donor,sum)
    by_donor <- by_donor[order(names(by_donor),method="radix")]
    # The publication used a descending NumPy quicksort on an
    # alphabetical series. Its displayed order for tied totals can
    # differ from a stable descending sort, including a tie at fourth.
    rank <- order(-by_donor,method="radix")
    if (anyDuplicated(by_donor)) {
      np <- reticulate::import("numpy",convert=FALSE)
      sorted <- reticulate::py_to_r(np$argsort(as.numeric(rev(by_donor)),kind="quicksort"))
      rank <- length(by_donor)-rev(as.integer(sorted))
      stopifnot(all(diff(by_donor[rank])<=0))
    }
    by_donor <- by_donor[rank]
    relative <- by_donor/max(sum(by_donor),1e-9)
    data.frame(lib=lib[1],chrom=chrom[1],start_mb=mb[1],end_mb=tail(mb,1)+1L,n_windows=nrow(d),state=state[1],
      gain_vs_B6=sum(state_gain_vs_B6),shared_site_alt_frac=sum(shared_site_alt_frac*shared_site_reads)/
        max(sum(shared_site_reads),1e-9),shared_site_reads=sum(shared_site_reads),
      main_donor=names(by_donor)[1],main_donor_read_share=relative[1],
      donors=paste(sprintf("%s:%.2f",names(head(relative,4)),head(relative,4)),collapse=";"),
      alt_frac=sum(alt_frac_donor_sites*reads_donor_sites)/max(sum(reads_donor_sites),1e-9),
      reads_donor_sites=sum(reads_donor_sites),offdonor_alt_frac=sum(offdonor_alt)/max(sum(offdonor_reads),1e-9),
      offdonor_reads=sum(offdonor_reads),row.names=NULL)
  })
}
genomic_blocks <- function(windows,ids) {
  d <- windows[order(match(windows$lib,ids),windows$chrom,windows$mb,method="radix"),]
  runs <- data.table::rleid(d$lib,d$chrom,d$state)
  use <- d$state!="B6"
  groups <- split(d[use,],runs[use])
  do.call(rbind,lapply(groups,collapse_region))
}
