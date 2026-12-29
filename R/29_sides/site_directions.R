# 29_sides/site_directions.R
# Compare the nominated and opposite flank in each sample before
# averaging the four matched mutant-minus-control differences.
source("29_sides/oriented_me3.R")
site_direction <- function(y) {
  change <- y[,5:8]-y[,1:4]
  # Keep the original left-to-right four-pair sum. Tests of sign
  # include exact zero as a third category.
  average <- ordered_mean(change)
  first <- (change[,1L]+change[,2L])/2
  last <- (change[,3L]+change[,4L])/2
  data.table(d=average,A=first,B=last,
    negative=first<0 & last<0,positive=first>0 & last>0,
    all_down=rowSums(change<0)==4L,all_up=rowSums(change>0)==4L)
}

# Condition the orientation weights on a subset. The independent
# H3K36me2 confirmation fraction always uses the entire selection.
occurrence <- function(site,y) {
  valid <- site$validation>0
  w <- site$weight
  overall <- data.table(chosen=mean(site$chosen),chosen_weighted=sum(w*site$chosen),
       held=mean(site$validation),held_weighted=sum(w*site$validation),
       held_positive=sum(valid),held_negative=sum(site$validation<0))
  groups <- list(all=rep(TRUE,nrow(site)),K36_confirmed=valid,K36_not_confirmed=!valid)
  results <- list()
  for (group in names(groups)) {
    use <- groups[[group]]
    if (!any(use)) next
    ss <- w[use]/sum(w[use])
    x <- y[use]
    a <- x$d
    summary <- data.table(subset=group,n=sum(use),n_chrom=uniqueN(site$chrom[use]),
      ess=1/sum(ss^2),mean=mean(a),median=median(a),
      q10=as.numeric(quantile(a,.1)),q90=as.numeric(quantile(a,.9)),
      signed_negative=sum(a<0),signed_positive=sum(a>0),signed_zero=sum(a==0),
      negative_halves=sum(x$negative),positive_halves=sum(x$positive),
      other_halves=sum(!x$negative & !x$positive),all_pairs_negative=sum(x$all_down),
      all_pairs_positive=sum(x$all_up),weighted_mean=sum(ss*a),
      weighted_negative=sum(ss*(a<0)),weighted_negative_halves=sum(ss*x$negative),
      weighted_positive_halves=sum(ss*x$positive),weighted_positive=sum(ss*(a>0)))
    results[[group]] <- cbind(overall,summary)
  }
  rbindlist(results)
}
