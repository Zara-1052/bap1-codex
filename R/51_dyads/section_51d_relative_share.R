# 51_dyads/section_51d_relative_share.R
# Where do 5mCG and 5hmCG share a denominator across conditions?
# Unit: a shared CpG, a whole locus, or the pooled panel.
# Inputs: 51c pooled first and second moments.
# Outputs: 51_dyads/tables/{share_dyads.tsv,share_estimands.tsv,
# share_library_pairs.tsv.gz}. Working directory: research/R
# Rscript 51_dyads/section_51d_relative_share.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/relative.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
sets <- get_all_moments(file.path(tables,"pooled_moments.rds"))

# 1. Give a position weight proportional to the product of the two
# typed totals S. Then the two 5hmCG shares use the same denominator.
# H1*S2 and S1*H2 are in squared percentage points. No division by
# a sparse single-position total is necessary.
share_product <- function(G,first,second) {
  a <- rep(0,16)
  b <- rep(0,16)
  a[first] <- 1/length(first)
  b[second] <- 1/length(second)
  stopifnot(!any(a*b!=0))
  A <- rep(a,each=2)
  B <- rep(b,each=2)
  h <- rep(c(0,1),16)
  product <- function(x,y) drop(crossprod(as.vector(outer(x,y)),matrix(G,nrow=32*32)))
  denominator <- product(A,B)
  stopifnot(all(denominator>0))
  left <- 100*product(A*h,B)/denominator
  right <- 100*product(A,B*h)/denominator
  stopifnot(all(left>=0 & left<=100),all(right>=0 & right<=100))
  data.frame(denominator,left,right,delta=right-left)
}
genes <- sets[["genes body all"]]
adult <- share_product(genes$gram$site,9:12,13:16)
print(head(adult))
print(genomic_interval(adult$delta))

# 2. Compare the ratio of panel means, the product at regional means
# and the product at each observed dyad. Use all 16 possible pairs
# of pools for each stage contrast as separate diagnostics.
estimates <- library_pairs <- list()
for (set in sets) {
  means <- set$means
  whole <- vapply(seq_len(20),function(i) tcrossprod(means[i,]),matrix(0,32,32))
  weighting <- list(whole=whole,locus=set$gram$locus,dyad=set$gram$site)
  for (contrast in names(comparisons)) {
    first <- comparisons[[contrast]][[1]]
    second <- comparisons[[contrast]][[2]]
    key <- data.frame(set$header,contrast)
    for (weight in names(weighting)) {
      s <- share_product(weighting[[weight]],first,second)
      estimates[[length(estimates)+1L]] <- data.frame(key,weight,left=s$left[1],right=s$right[1],
                avg_sum_product=s$denominator[1],genomic_interval(s$delta))
    }
    for (i in first) for (j in second) {
      # The direct pair ratio uses one pair of M,H columns per pool.
      z <- set$gram$site[2*i-c(1,0),2*j-c(1,0),1]
      library_pairs[[length(library_pairs)+1L]] <- data.frame(key,
        first=pools$sample_id[i],second=pools$sample_id[j],same_sex=pools$sex[i]==pools$sex[j],
        same_batch=pools$batch[i]==pools$batch[j],
        difference=100*(sum(z[,2])-sum(z[2,]))/sum(z),avg_sum_product=sum(z))
    }
  }
}
results <- bind_rows(estimates)
pairs <- bind_rows(library_pairs)
bounds <- pairs %>% group_by(panel,window,contrast) %>%
  summarise(pair_min=min(difference),pair_max=max(difference),n_positive=sum(difference>0),
            pair_n=n(),.groups="drop")
dyads <- inner_join(filter(results,weight=="dyad"),bounds,by=c("panel","window","contrast"),
                    relationship="one-to-one")
stopifnot(all(dyads$pair_n==16),all(dyads$value>=dyads$pair_min & dyads$value<=dyads$pair_max))
print(filter(dyads,contrast=="adult",panel %in% c("genes","grid","atac_gain","atac_loss","ub_gain")) %>%
        dplyr::select(panel,window,n,left,right,value,pair_min,pair_max,n_positive))
write_precise(results,file.path(tables,"share_estimands.tsv"),10)
write_precise(pairs,file.path(tables,"share_library_pairs.tsv.gz"),10)
write_precise(dyads,file.path(tables,"share_dyads.tsv"),10)
cat("Share estimates and library comparisons in",tables,"\n")
