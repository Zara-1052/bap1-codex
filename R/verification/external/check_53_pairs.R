# Rscript verification/external/check_53_pairs.R
# Independent enumeration under the exact source draws. Keep the
# dataset boundaries explicit. The first two tests are algebraic, the
# last compares chromosome 19 calls and different held-out pools.
source("53_sequence/sequence_pairs.R")
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
# Direct average over every allowed pair and its two assignments.
brute <- function(state,score,region) {
  results <- list()
  for (window in unique(region)) {
    high <- which(region==window & score>=.5)
    low <- which(region==window & score<= -.5)
    if (!length(high) || !length(low)) next
    draws <- expand.grid(i=high,j=low,k=1:2)
    values <- lapply(seq_len(nrow(draws)),function(row) {
      left <- state[draws$i[row], ,draws$k[row], ]
      right <- state[draws$j[row], ,3-draws$k[row], ]
      s <- list()
      for (j in 1:4) {
        s[[paste0("factor_",forms[j],"_p")]] <- left[2,j]*right[1,j]
        s[[paste0("factor_",forms[j],"_q")]] <- right[2,j]*left[1,j]
        s[paste0(forms[j],c("_h0","_h1","_l0","_l1"))] <- as.list(c(left[,j],right[,j]))
      }
      for (pair in product_pairs) {
        a <- match(substr(pair,1,1),forms)
        b <- match(substr(pair,2,2),forms)
        s[[paste0("odds_",pair,"_p")]] <- left[2,a]*left[1,b]*right[2,b]*right[1,a]
        s[[paste0("odds_",pair,"_q")]] <- left[2,b]*left[1,a]*right[2,a]*right[1,b]
        for (j in 1:2) {
          name <- c("base","end")[j]
          s[[paste(name,pair,"p",sep="_")]] <- left[j,a]*right[j,b]
          s[[paste(name,pair,"q",sep="_")]] <- left[j,b]*right[j,a]
        }
      }
      unlist(s)
    })
    results[[as.character(window)]] <- colMeans(do.call(rbind,values))
  }
  do.call(rbind,results)
}
compare <- function(y,q,id,label) {
  group <- paired_windows(q,id)
  z <- compare_pair_classes(single_site_products(y),group)
  alt <- brute(y,q,id)
  stopifnot(all(group$selected==as.numeric(rownames(alt))))
  differences <- abs(z-alt[,colnames(z)])
  stopifnot(max(differences)<1e-10)
  cat(label,nrow(z),"windows, largest discrepancy",max(differences),"\n")
  data.frame(label,index=group$selected,max_error=apply(differences,1,max),z)
}
rng <- np$random$default_rng(836417L)
region <- rep(1:93,array_from_file(rng$integers(5L,20L,size=93L)))
n <- length(region)
score <- array_from_file(rng$normal(size=n))
original <- array_from_file(rng$dirichlet(c(2,.7,1),size=n))
ratio <- exp(array_from_file(rng$normal(size=reticulate::tuple(93L,3L))))[region, ]
test_null <- function(ratios,label) {
  changed <- original*ratios
  changed <- changed/rowSums(changed)
  state <- array(0,c(n,2,2,4))
  for (k in 1:2) {
    state[,1,k, ] <- cbind(original[,2]+original[,3],original)
    state[,2,k, ] <- cbind(changed[,2]+changed[,3],changed)
  }
  compare(state,score,region,label)
}
a <- test_null(ratio,"distinct multipliers")
for (pair in c("MU","HU","HM")) stopifnot(max(abs(a[[paste0("odds_",pair,"_p")]]-
                                    a[[paste0("odds_",pair,"_q")]]))<1e-12)
stopifnot(max(abs(a$odds_TU_p-a$odds_TU_q))>.002)
ratio[,3] <- ratio[,2]
b <- test_null(ratio,"common multiplier")
gap <- max(abs(b$T_h1-b$T_l1-b$T_h0+b$T_l0))
stopifnot(max(abs(b$odds_TU_p-b$odds_TU_q))<1e-12,abs(gap-.2273393858284244)<1e-12)
cat("Maximum percentage-scale response gap in fractions",gap,"\n")
different <- array_from_file(rng$dirichlet(c(2,.8,1),size=reticulate::tuple(n,2L,2L)))
state <- array(0,c(n,2,2,4))
state[, , ,2:4] <- different
state[, , ,1] <- different[, , ,2]+different[, , ,3]
c1 <- compare(state,score,region,"independent")
stopifnot(nrow(c1)==87L)

pop <- word_population("chr19")
y <- lab_measurements("chr19",pop)
lab <- fractions(y)
pools <- dna_pools()
rng <- np$random$default_rng(625185L)
sample <- array_from_file(rng$choice(nrow(pop$windows),size=35L,replace=FALSE))+1L
use <- which(pop$region %in% sample)
score <- read_preferences()$profiles["primary",pop$code[use]+1L,"A"]
real <- list()
for (key in c("00","11","12","batch","21","22")) {
  pair <- lab_pair(lab[use, , ,drop=FALSE],key,pools)
  for (j in 1:4) for (k in 1:2) {
    old <- if (key %in% c("00","batch")) key else substr(key,ceiling(j/2),ceiling(j/2))
    ids <- switch(old,"00"=(2*k-1):(2*k),batch=c(k,k+2),"1"=2*k,"2"=2*k-1)
    s <- 4L*(j-1L)+ids
    for (field in 1:3) {
      values <- y[use,(s-1)*5L+field,drop=FALSE]
      stopifnot(max(abs(rowMeans(values)/100-pair[,j,k,c(1,3,4)[field]]))<1e-12)
    }
  }
  real[[key]] <- compare(pair[,3:4, , ,drop=FALSE],score,pop$region[use],key)
  stopifnot(nrow(real[[key]])==31)
}
for (j in head(which(pop$masks$loss11),25)) {
  use <- which(pop$region==j)
  stopifnot(all(pop$grid[pop$sub[use]]%/%500==pop$windows$start[j]%/%500))
  average <- colMeans(y[use,seq(1,80,5)])
  stopifnot((average[9]+average[11]-average[1]-average[3])/2<= -20+1e-5)
}
write_precise(dplyr::bind_rows(a,b,c1),"verification/external/53_exact_nulls.tsv.gz")
write_precise(dplyr::bind_rows(real),"verification/external/53_enumeration.tsv.gz")
