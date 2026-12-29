# 68_orientation/direct_balance.R
# An independent reconstruction from raw strand counts. This second
# path uses explicit joins of occupied cells and calculates excluded
# fractions including deletions, differences and no-calls.
source("68_orientation/oriented_rates.R")
direct_fields <- c("T","H","M","fail","missing","depth")
rates_from_counts <- function(raw,first,reverse) {
  v <- raw[,first,,]+raw[,first+1L,,]
  total <- v[,,1]+v[,,2]
  valid <- total+v[,,3]
  excluded <- v[,,4]+v[,,5]+v[,,6]+v[,,7]
  failed <- v[,,5]/(valid+v[,,5])
  stopifnot(min(valid)>=10L)
  side <- function(strand) {
    select <- cbind(seq_along(strand),strand)
    cbind(T=100*total[select]/valid[select],H=100*v[,,1][select]/valid[select],
       M=100*v[,,2][select]/valid[select],fail=100*failed[select],
       missing=100*excluded[select]/(valid[select]+excluded[select]),depth=valid[select])
  }
  list(hi=side(1L+reverse),lo=side(2L-reverse),low_failure=rowSums(failed>.15)==0)
}

# For each selected site return the two observed sides and both
# identifiers of the chemistry bins. The integer cast stabilizes
# exact rational boundaries independently of the rounded version.
match_frame <- function(d,i,loss,response,reference,test) {
  high <- response$hi[i,]
  low <- response$lo[i,]
  target <- (high+low)/2
  other <- (reference$hi[i,]+reference$lo[i,])/2
  covars <- if (test=="self5") target else other
  n <- if (test=="self5") 20L else 10L
  bins <- function(x) pmin(as.integer(x*n/100+1e-10),n-1L)
  frame <- data.frame(site=i,word=d$words[i],arm=ifelse(loss[i],"loss","gain"),
       region=d$region[i],avg_T=target[,"T"],avg_H=target[,"H"],other_T=other[,"T"],
       other_H=other[,"H"],binT=bins(covars[,"T"]),binH=bins(covars[,"H"]))
  for (field in direct_fields) {
    frame[[paste0(field,"_hi")]] <- high[,field]
    frame[[paste0(field,"_lo")]] <- low[,field]
    if (field=="depth") next
    gap <- high[,field]-low[,field]
    frame[[paste0(field,"_gap")]] <- gap
    if (field %in% c("T","H")) {
      frame[[paste0(field,"_gt")]] <- as.integer(gap>1e-10)
      frame[[paste0(field,"_lt")]] <- as.integer(gap< -1e-10)
      frame[[paste0(field,"_eq")]] <- as.integer(abs(gap)<=1e-10)
    }
  }
  frame
}

# A cell contributes only with support in both groups. Keep unmatched
# rows for inspection and give each supported group the lesser mass.
attach_weights <- function(frame) {
  keys <- c("word","binT","binH")
  groups <- frame %>% group_by(word,binT,binH) %>%
      summarise(gain_n=sum(arm=="gain"),loss_n=sum(arm=="loss"),.groups="drop") %>%
      mutate(shared=pmin(gain_n,loss_n))
  left_join(frame,groups,by=keys,relationship="many-to-one") %>%
      mutate(weight=shared/if_else(arm=="gain",gain_n,loss_n))
}

# Compute lower contributions first, counting failures as unmodified.
# If their true T is common in each matched cell and strand, only
# differences in excluded mass can affect the gain-minus-loss contrast.
# With unconstrained T the adverse allocations in each arm can differ.
gap_bounds <- function(d) {
  fields <- c("fail_hi","fail_lo","missing_hi","missing_lo","fails_min_hi","fails_min_lo",
              "all_excluded_min_hi","all_excluded_min_lo")
  means <- d %>% group_by(word,binT,binH,arm) %>%
       summarise(shared=first(shared),across(all_of(fields),mean),.groups="drop")
  gain <- filter(means,arm=="gain")
  loss <- filter(means,arm=="loss")
  stopifnot(identical(gain[c(1:3,5)],loss[c(1:3,5)]))
  limit <- function(field,label) {
    a <- paste0(label,"_min_hi")
    b <- paste0(label,"_min_lo")
    high <- paste0(field,"_hi")
    low <- paste0(field,"_lo")
    base <- (gain[[a]]-loss[[a]])-(gain[[b]]-loss[[b]])
    h <- gain[[high]]-loss[[high]]
    l <- gain[[low]]-loss[[low]]
    endpoints <- cbind(common_min=base+pmin(0,h)-pmax(0,l),
          common_max=base+pmax(0,h)-pmin(0,l),
          free_min=base-gain[[low]]-loss[[high]],free_max=base+gain[[high]]+loss[[low]])
    setNames(colSums(endpoints*gain$shared)/sum(gain$shared),paste(label,colnames(endpoints),sep="_"))
  }
  c(limit("fail","fails"),limit("missing","all_excluded"))
}

# Separate weighted rates from the unweighted counts of signs.
direct_means <- function(d,assigned) {
  exclude <- c("site","word","binT","binH","region","arm","gain_n","loss_n","weight","shared")
  fields <- setdiff(names(d),exclude)
  signs <- grep("_(gt|lt|eq)$",fields,value=TRUE)
  results <- lapply(c("gain","loss"),function(name) {
    x <- d[d$arm==name,]
    weights <- x$weight
    n <- sum(weights)
    size <- data.frame(arm=name,base=sum(assigned$arm==name),n=nrow(x),
        tiles=length(unique(x$region)),motifs=length(unique(x$word)),target_weight=round(n),
        effective=n^2/sum(weights^2))
    stopifnot(abs(n-round(n))<1e-7,sum(x$T_gt+x$T_lt+x$T_eq)==nrow(x),
        sum(x$H_gt+x$H_lt+x$H_eq)==nrow(x))
    avg <- colSums(weights*as.matrix(x[fields]))/n
    counts <- setNames(colSums(x[signs]),paste0(signs,"_n"))
    data.frame(size,as.list(avg),as.list(counts))
  })
  dplyr::bind_rows(results)
}
