# 56_direction/within_word_odds.R
# Each row is a written motif. The two groups can differ greatly in
# the probability of seeing one modified and one unmodified read.
source("56_direction/discordant_draws.R")
pool_motifs <- function(gain,loss) {
  keep <- gain[,"n"]>0 & loss[,"n"]>0
  if (!any(keep)) return(NULL)
  x <- gain[keep,,drop=FALSE]
  y <- loss[keep,,drop=FALSE]
  compares <- x[,"high_only"]*y[,"low_only"]
  reverse <- x[,"low_only"]*y[,"high_only"]
  exposure <- x[,"n"]+y[,"n"]
  discordance <- rowSums(x[,c("high_only","low_only"),drop=FALSE])+
                 rowSums(y[,c("high_only","low_only"),drop=FALSE])
  ok <- discordance>0
  forward_sum <- sum(compares/exposure)
  reverse_sum <- sum(reverse/exposure)
  favorable <- sum(compares[ok]/discordance[ok])
  opposite <- sum(reverse[ok]/discordance[ok])
  if (min(forward_sum,reverse_sum,favorable,opposite)<=0) return(NULL)
  info <- (compares+reverse)/exposure
  c(by_exposure=log2(forward_sum/reverse_sum),MH=log2(favorable/opposite),
        shared_motifs=sum(keep),shared_pairs=sum(pmin(x[,"n"],y[,"n"])),
        info=sum(info),effective_weight=sum(info)^2/sum(info^2))
}
# Each chromosome is subtracted in both animals and in both arms
# before selecting shared words. No imputation for a zero product.
compare_words <- function(cells,series,rule,class_name,screen) {
  block <- function(j,group) {
    selected <- cells[[paste(rule,j,class_name)]]$values[[paste(screen,group)]]
    word_blocks(selected)
  }
  pairs <- list(block(1,"gain"),block(1,"loss"),block(2,"gain"),block(2,"loss"))
  drop_chr <- function(data,k) if (k==0) data$total else data$total-data$by_chr[,k,]
  observations <- estimates <- excluded <- list()
  for (k in 0:19) {
    z <- lapply(pairs,drop_chr,k=k)
    both_gain <- z[[1]]+z[[3]]
    both_loss <- z[[2]]+z[[4]]
    info <- data.frame(series,rule,class_name,screen,omit=k)
    levels <- do.call(rbind,lapply(c(z,list(both_gain,both_loss)),colSums))
    observations[[k+1]] <- data.frame(info,animal=rep(c("1","2","joint"),each=2),
                           group=rep(c("gain","loss"),3),levels,row.names=NULL)
    # Two animals provide two independent cross-animal contrasts as
    # well as the two within-mouse contrasts and the pooled comparison.
    fitted <- list("1"=pool_motifs(z[[1]],z[[2]]),"2"=pool_motifs(z[[3]],z[[4]]),
         "1vs2"=pool_motifs(z[[1]],z[[4]]),"2vs1"=pool_motifs(z[[3]],z[[2]]),
         joint=pool_motifs(both_gain,both_loss))
    present <- lengths(fitted)>0
    if (any(present)) estimates[[k+1]] <- data.frame(info,animal=names(fitted)[present],
                          do.call(rbind,fitted[present]),row.names=NULL)
    if (any(!present)) excluded[[k+1]] <- data.frame(info,animal=names(fitted)[!present])
  }
  list(raw=dplyr::bind_rows(observations),estimates=dplyr::bind_rows(estimates),missing=dplyr::bind_rows(excluded))
}
# Aggregate all 80 full and leave-one-out observations when available.
# Report the range across screens separately from genomic uncertainty.
summarize_odds <- function(data,fields,by_group=FALSE) {
  grouping <- c("series","rule","class_name","animal",if (by_group) "group")
  blocks <- split(data,do.call(paste,data[grouping]))
  dplyr::bind_rows(lapply(blocks,function(g) {
    if (nrow(g)!=80 || !all(is.finite(as.matrix(g[fields])))) return(NULL)
    order <- order(g$screen,g$omit)
    g <- g[order,]
    stopifnot(all(g$omit==rep(0:19,4)),all(g$screen==rep(as.integer(age_screens),each=20)))
    splits <- lapply(age_screens,function(screen) as.matrix(g[as.character(g$screen)==screen,fields]))
    s <- screen_interval(splits)
    data.frame(g[rep(1,nrow(s)),grouping],metric=s$measure,s[,-1],row.names=NULL)
  }))
}
