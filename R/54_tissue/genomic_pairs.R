# 54_tissue/genomic_pairs.R
# Aggregate strand calls for a single library, chromosome and policy.
# 'loc' counts strands starting at zero. R1 has priority over R2
# separately for each strand. Both strands must then be observed.
opposite_strands <- function(e,grid) {
  index <- match(e$position,grid$pos)
  supported <- !is.na(index)
  loc <- 2L*(index-1L)+e$strand
  paired <- e$first_pair
  rules <- list(either=paired,single=e$first_read,no_dup_filter=e$insert>0,
    earlier=paired & e$block<8L,later=paired & e$block>=8L,
    middle_length=paired & e$insert>=250L & e$insert<=600L)
  matches <- list()
  for (rule in names(rules)) {
    keep <- which(rules[[rule]] & supported)
    x <- data.table::data.table(loc=loc[keep],mate=e$mate[keep],call=e$retained[keep])
    counts <- x[,.(n=.N,m=sum(call)),by=.(loc,mate)]
    data.table::setorder(counts,loc,mate)
    options <- setNames(list(counts[!duplicated(loc)]),rule)
    if (rule=="either") {
      options$r1 <- counts[mate==1L]
      options$r2 <- counts[mate==2L]
    }
    for (name in names(options)) {
      y <- options[[name]]
      start <- which(diff(y$loc %/% 2L)==0L)
      stopifnot(all(y$loc[start] %% 2L==0L),all(y$loc[start+1L]==y$loc[start]+1L))
      matches[[name]] <- data.frame(i=y$loc[start] %/% 2L+1L,
         plus_mate=y$mate[start],plus_m=y$m[start],plus_n=y$n[start],
         minus_mate=y$mate[start+1L],minus_m=y$m[start+1L],minus_n=y$n[start+1L])
    }
  }
  matches
}
strand_models <- list(marginal="TM",relative=c("TM","A","B","D1"),first=c("E1","A","B","D1"),
                    separate=c("TM","TH","A","B","D1"),shifted="negative")

# Assemble the terms once per chromosome. The shifted TM score uses
# nearby flanks with an inserted CG. It should not predict a technical
# strand bias at the actual cytosine if the exact sequence matters.
strand_predictors <- function(score) {
  index <- score$complement+1L
  oriented <- score$profiles["forward", ,1:7]
  reversed <- oriented[index, ]
  stopifnot(max(abs(reversed-score$profiles["reverse", ,1:7]))<1e-10)
  oriented-reversed
}
paired_statistics <- function(pairs,grid,same,predictors) {
  j <- pairs$i
  keep <- same[j] & grid$codes[j]>=0L & grid$shifted[j]>=0L
  ix <- j[keep]
  x <- cbind(predictors[grid$codes[ix]+1L, ,drop=FALSE],
             negative=predictors[grid$shifted[ix]+1L,"TM"])
  plus <- 100*(pairs$plus_m[keep]/pairs$plus_n[keep])
  minus <- 100*(pairs$minus_m[keep]/pairs$minus_n[keep])
  dx <- x[,"TM"]
  strong <- abs(dx)>=1
  high <- ifelse(dx[strong]>0,plus[strong],minus[strong])
  low <- ifelse(dx[strong]>0,minus[strong],plus[strong])
  counts <- data.frame(observed=length(j),n=length(ix),sum_plus=sum(plus),sum_minus=sum(minus),
           strong=sum(strong),high=sum(high),low=sum(low),dx=sum(abs(dx[strong])),
           higher=sum(high>low),lower=sum(high<low),ties=sum(high==low))
  design <- cbind(constant=1,x,difference=plus-minus)
  list(table=counts,moment=crossprod(design),keep=keep,design=design)
}
