# 57_em/strand_moments.R
# Compare measurements from the same genomic positions in distinct
# animals or pools. Rows are sites, columns are predictors and outcomes.
source("57_em/oriented_dyads.R")
moment_groups <- c("gain","stable","loss","background","gain_KR","gain_Aclow",
                   "gain_neither_noac","gain_remainder","loss_ac_loss")
test_batch <- function(screen) 3L-as.integer(substr(screen,2L,2L))
# Male control, male mutant, female control, female mutant in one batch.
batch_order <- function(batch) batch+c(0L,4L,2L,6L)
em_outcomes <- function(data,rows,batch) {
  samples <- batch_order(batch)
  v <- data$percent[rows,samples,]
  n <- data$depth[rows,samples,]
  stopifnot(min(n)>0,all(is.finite(v)))
  list(T_minus=v[,,1]-v[,,2],T_mean=(v[,,1]+v[,,2])/2,log2_depth=log2(n[,,1]/n[,,2]))
}

# The third dimension indexes chromosomes. The intercept gives both
# the sample size and every column sum from this same matrix.
chrom_products <- function(z,chrom) {
  stopifnot(nrow(z)==length(chrom),all(chrom %in% 1:19),all(is.finite(z)),all(z[,1]==1))
  i <- split(seq_along(chrom),factor(chrom,levels=1:19))
  by_chrom <- vapply(i,function(k) crossprod(z[k,,drop=FALSE]),matrix(0,ncol(z),ncol(z)))
  dimnames(by_chrom) <- list(colnames(z),colnames(z),autosomes)
  by_chrom
}
omit_products <- function(by_chrom) {
  total <- apply(by_chrom,c(1,2),sum)
  out <- array(total,c(dim(total),20L),dimnames=c(dimnames(total),list(c("full",autosomes))))
  out[,,-1] <- out[,,-1]-by_chrom
  out
}
# One model at a time. If the full set or an omission has weak support
# show which deletion caused the loss of rank.
moment_fit <- function(gram,terms,outcome,limit=1e4) {
  b <- array(NA_real_,c(length(terms),length(outcome),dim(gram)[3]),
        dimnames=list(dimnames(gram)[[1]][terms],dimnames(gram)[[2]][outcome],dimnames(gram)[[3]]))
  for (i in seq_len(dim(gram)[3])) {
    x <- gram[terms,terms,i]
    if (kappa(x,exact=TRUE)>=limit) stop("Weak design at ",dimnames(gram)[[3]][i])
    b[,,i] <- solve(x,gram[terms,outcome,i,drop=FALSE][,,1])
  }
  b
}
# Projection cross-products include an intercept. Subtract the constant
# component when asking what sequence explains beyond the observed mean.
fitted_products <- function(gram,terms,outcome) {
  b <- moment_fit(gram,terms,outcome)
  vapply(seq_len(dim(gram)[3]),function(i) crossprod(gram[terms,outcome,i],b[,,i]),
         matrix(0,length(outcome),length(outcome)))
}

# Give each written 8-mer its own mean. Repeat the grouping after each
# omission so the held-out chromosome cannot set its own fitted mean.
word_products <- function(y,chrom,word) {
  n <- 4096L
  stopifnot(all(word>=0 & word<n))
  id <- (chrom-1L)*n+word+1L
  data <- rowsum(cbind(n=1,y),id,reorder=FALSE)
  blocks <- matrix(0,n*19L,ncol(data))
  blocks[as.integer(rownames(data)),] <- data
  dim(blocks) <- c(n,19L,ncol(data))
  totals <- apply(blocks,c(1,3),sum)
  count <- integer(20L)
  gram <- array(0,c(ncol(y),ncol(y),20L))
  for (k in 0:19) {
    cells <- if (k==0L) totals else totals-blocks[,k,]
    use <- cells[,1]>0
    count[k+1L] <- sum(use)
    gram[,,k+1L] <- crossprod(cells[use,-1,drop=FALSE]/sqrt(cells[use,1]))
  }
  list(gram=gram,occupied=count)
}

# Multiply only across the two sexes. A single pool is never squared.
# The signed change product can be negative if the changes disagree.
cross_sex <- function(g,n) {
  control <- g[1,3,]/n
  mutant <- g[2,4,]/n
  shared <- (g[2,3,]/n+g[1,4,]/n)/2
  cbind(C=control,M=mutant,shared=shared,delta=control+mutant-2*shared,
        delta_on_C=shared-control,delta_on_M=mutant-shared,
        M_minus_C=mutant-control,change_mean=(control+mutant)/2)
}
# Return raw, centered, predicted and residual sums. Unique contributions
# are full predictions minus predictions without the indicated term.
em_components <- function(gram,y,chrom,word) {
  response <- 8:11
  n <- gram[1,1,]
  raw <- gram[response,response,]
  mean_sum <- vapply(1:20,function(i) tcrossprod(gram[1,response,i])/n[i],matrix(0,4,4))
  components <- list(raw=raw,centered=raw-mean_sum,intercept=mean_sum)
  models <- list(scores=1:5,shifted=c(1L,6L,7L),A=1:2,adjusted=1:7)
  for (name in names(models)) {
    fitted <- fitted_products(gram,models[[name]],response)
    components[[name]] <- fitted-mean_sum
    components[[paste0("after_",name)]] <- raw-fitted
  }
  for (i in 2:7) {
    reduced <- fitted_products(gram,setdiff(1:7,i),response)
    components[[paste0("unique_",strand_terms[i])]] <- components$adjusted-(reduced-mean_sum)
  }
  word_fit <- word_products(y,chrom,word)
  components$motif <- word_fit$gram-mean_sum
  components$after_motif <- raw-word_fit$gram
  list(moments=lapply(components,cross_sex,n=n),words=word_fit$occupied[1])
}

# A coefficient for an additive score is not a coefficient on each
# nucleotide. The unrestricted fit includes all nine individual indicators.
sequence_slopes <- function(models,word,chrom,y) {
  fitted <- lapply(models,function(model) {
    x <- model[word+1L,]
    g <- omit_products(chrom_products(cbind(x,y),chrom))
    moment_fit(g,seq_len(ncol(x)),ncol(x)+1:4,Inf)
  })
  z <- fitted$partition
  list(A=fitted$original["A",,],additive=z["additive",,],residual=z["residual",,],
       additive_minus_residual=z["additive",,]-z["residual",,],
       A_after_bases=fitted$bases["A",,])
}
