# 51_dyads/composition.R
# Estimate a repeated factor from distinct biological pools. For
# example the sum over i != j is the product of the two sums less
# the same-pool products. Split estimates instead cross two halves.
distinct_pools <- function(S,H,split) {
  choices <- list(batch=c(1,3),sex=c(1,2),diagonal=c(1,4))
  if (split %in% names(choices)) {
    a <- choices[[split]]
    b <- setdiff(1:4,a)
    sa <- (S[,a[1]]+S[,a[2]])/2
    sb <- (S[,b[1]]+S[,b[2]])/2
    ha <- (H[,a[1]]+H[,a[2]])/2
    hb <- (H[,b[1]]+H[,b[2]])/2
    ss <- sa*sb
    hs <- (ha*sb+hb*sa)/2
    s <- (sa+sb)/2
    h <- (ha+hb)/2
  } else {
    if (split!="all") {
      drop <- match(split,paste0("drop_",c("F1","F2","M1","M2")))
      S <- S[,-drop]
      H <- H[,-drop]
    }
    n <- ncol(S)
    s <- rowMeans(S)
    h <- rowMeans(H)
    ss <- (n*s*s-rowMeans(S*S))/(n-1)
    hs <- (n*s*h-rowMeans(S*H))/(n-1)
  }
  list(s=s,h=h,u=1-s,ss=ss,hs=hs,su=s-ss,hu=h-hs)
}

# A combines mutant S with control U, B the opposite. The four rows
# of the source derivation differ in their additional weight, S on
# neither side, the control side, the mutant side or both sides.
# Zero placeholders keep the layout fixed when a share is undefined.
composition_terms <- function(S,H,split) {
  a <- distinct_pools(S[,1:4],H[,1:4],split)
  b <- distinct_pools(S[,5:8],H[,5:8],split)
  plain <- cbind(a$u*b$s,a$s*b$u,0,a$u*b$h,a$h*b$u,0)
  ctrl <- cbind(a$su*b$s,a$ss*b$u,a$hu*b$s,a$su*b$h,a$hs*b$u,0)
  mut <- cbind(a$u*b$ss,a$s*b$su,0,a$u*b$hs,a$h*b$su,a$s*b$hu)
  both <- cbind(a$su*b$ss,a$ss*b$su,a$hu*b$ss,a$su*b$hs,a$hs*b$su,a$ss*b$hu)
  cbind(plain,ctrl,mut,both)
}

# Enumerate the 12 ordered choices for each genotype at a sample
# of positions. This is also a way to see which factors use each pool.
enumerate_pairs <- function(S,H) {
  out <- matrix(0,nrow(S),24)
  pairs <- subset(expand.grid(first=1:4,second=1:4),first!=second)
  for (a in seq_len(nrow(pairs))) for (b in seq_len(nrow(pairs))) {
    i <- pairs$first[a]
    j <- pairs$second[a]
    k <- pairs$first[b]+4
    l <- pairs$second[b]+4
    u0 <- 1-S[,i]
    u1 <- 1-S[,k]
    A <- S[,k]*u0
    B <- S[,i]*u1
    w0 <- S[,j]
    w1 <- S[,l]
    h0 <- H[,j]
    h1 <- H[,l]
    out <- out+cbind(A,B,0,H[,k]*u0,H[,i]*u1,0,
       w0*A,w0*B,h0*A,w0*H[,k]*u0,h0*B,0,
       w1*A,w1*B,0,h1*A,w1*H[,i]*u1,h1*B,
       w0*w1*A,w0*w1*B,h0*w1*A,h1*w0*A,h0*w1*B,h1*w0*B)
  }
  out/nrow(pairs)^2
}
