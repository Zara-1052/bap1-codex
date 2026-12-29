# 67_snp_blocks/carrier_tests.R
# The columns of the matrix are animals. Within a permutation all
# windows receive the SAME shuffled vector of labels. A missing dosage
# stays missing. Only rows meeting both depth floors contribute.

label_draws <- function(labels,repetitions,seed) {
  np <- reticulate::import("numpy",convert=FALSE)
  random <- np$random$default_rng(as.integer(seed))
  # Match NumPy's permutation of the original object vector.
  source <- np$array(as.list(unname(labels)),dtype="object")
  t(vapply(seq_len(repetitions),function(i)
    as.character(reticulate::py_to_r(random$permutation(source)))=="mut",logical(length(labels))))
}

# Encode each (mutant carriers, measured mutants, control carriers,
# measured controls) table as an integer. Indexing reuses the exact
# two-sided test for identical tables. No approximation of P is needed.
carrier_code <- function(a,n,b,m) {
  if (any(n>=64 | m>=64 | a>n | b>m)) stop("Unexpected table margins")
  as.integer(a+64*(n+64*(b+64*m)))
}
decode_tables <- function(codes) {
  a <- codes%%64L
  n <- codes%/%64L%%64L
  b <- codes%/%4096L%%64L
  m <- codes%/%262144L
  data.frame(a,n,b,m)
}
fisher_tails <- function(a,n,b,m) {
  # The sum is an integer for every table here. Even the largest
  # denominator choose(50,25) is below the exact binary64 limit.
  stopifnot(n+m<=52L)
  values <- seq.int(max(0L,a+b-m),min(n,a+b))
  ways <- round(choose(n,values))*round(choose(m,a+b-values))
  included <- ways<=ways[values==a]
  exact <- sum(ways[included])/round(choose(n+m,a+b))
  # Endpoints for a separate reproduction of the historical numerical
  # route. At the mode the entire distribution contributes.
  if (all(included)) return(c(probability=1,lower=a+b,upper=a+b+1L))
  lower <- min(values[!included])-1L
  upper <- max(values[!included])+1L
  c(probability=exact,lower=lower,upper=upper)
}
carrier_probabilities <- function(codes) {
  distinct <- unique(codes[!is.na(codes)])
  counts <- decode_tables(distinct)
  tails <- t(vapply(seq_len(nrow(counts)),function(i)
    fisher_tails(counts$a[i],counts$n[i],counts$b[i],counts$m[i]),numeric(3)))
  # The two single tails in the original Fisher routine used SciPy's
  # distribution functions. Last bits can break mathematically equal
  # ties in the comparison against a permutation minimum.
  distribution <- reticulate::import("scipy.stats",convert=FALSE)$hypergeom
  total <- counts$n+counts$m
  carriers <- counts$a+counts$b
  lower <- reticulate::py_to_r(distribution$cdf(tails[,"lower"],total,counts$n,carriers))
  upper <- reticulate::py_to_r(distribution$sf(tails[,"upper"]-1L,total,counts$n,carriers))
  historical <- pmin(1,as.numeric(lower)+as.numeric(upper))
  exact <- tails[,"probability"]
  if (max(abs(exact-historical))>1e-12) stop("Check the conditional tails")
  data.frame(code=distinct,historical=historical,exact=exact,row.names=NULL)
}

# Calculate both observed and null probabilities from exactly the
# requested rows and animal columns. Build the complete count table
# for each label vector before applying its own per-arm depth test.
test_carriers <- function(carrier,mutant,draws,minimum) {
  stopifnot(ncol(carrier)==length(mutant),ncol(draws)==length(mutant),
            all(rowSums(draws)==sum(mutant)))
  cases <- t(rbind(mutant,draws))*1
  called <- !is.na(carrier)
  positive <- carrier
  positive[!called] <- 0
  a <- positive %*% cases
  n <- called %*% cases
  b <- rowSums(positive)-a
  m <- rowSums(called)-n
  codes <- carrier_code(a,n,b,m)
  codes[n<minimum | m<minimum] <- NA_integer_
  probabilities <- carrier_probabilities(codes)
  index <- match(codes,probabilities$code)
  p <- matrix(probabilities$historical[index],nrow=nrow(carrier))
  p_exact <- matrix(probabilities$exact[index],nrow=nrow(carrier))
  min_exact <- apply(p_exact[,-1,drop=FALSE],2,min,na.rm=TRUE)
  adjusted_exact <- vapply(p_exact[,1],function(value)
    if (is.na(value)) NA_real_ else (1+sum(min_exact<=value))/(1+length(min_exact)),0)
  null <- apply(p[,-1,drop=FALSE],2,min,na.rm=TRUE)
  observed <- p[,1]
  adjusted <- vapply(observed,function(value)
    if (is.na(value)) NA_real_ else (1+sum(null<=value))/(1+length(null)),0)
  list(observed=data.frame(n_mut=n[,1],n_ctrl=m[,1],mut_carriers=a[,1],ctrl_carriers=b[,1],
                           p_carrier=observed,p_carrier_fwer_perm=adjusted,row.names=NULL),
       min_p=null,table_codes=matrix(codes,nrow=nrow(carrier)),probabilities=probabilities,
       exact_p=p_exact[,1],min_exact=min_exact,adjusted_exact=adjusted_exact)
}
