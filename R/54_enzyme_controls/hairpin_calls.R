# 54_enzyme_controls/hairpin_calls.R
# The outside strings identify the two converted read halves.
# Read each central CpG in its own orientation. Rebuild the original
# 22 bases by pairing one half with the reversed other half.
left_end <- "GAGTGTGATTAGGTTTTTATTGTT"
right_end <- "GGTAGTGAGAGTTTAGTTATATTT"
base_pairs <- c(AT="A",CG="C",TG="C",GC="G",GT="G",TA="T")
decode_hairpins <- function(reads) {
  left <- nchar(left_end)
  right <- nchar(reads)-nchar(right_end)
  central_a <- substr(reads,left+11L,left+12L)
  central_b <- substring(reads,right-11L,right-10L)
  boundary <- startsWith(reads,left_end) & endsWith(reads,right_end)
  good <- boundary & central_a %in% c("CG","TG") & central_b %in% c("CG","TG")
  a <- substr(reads[good],left+1L,left+22L)
  b <- substring(reads[good],right[good]-21L,right[good])
  x <- word <- repair <- opposite <- rep("",length(a))
  largest <- rep(10L,length(a))
  for (i in 1:22) {
    first <- substr(a,i,i)
    second <- substr(b,23L-i,23L-i)
    reconstructed <- base_pairs[paste0(first,second)]
    bad <- is.na(reconstructed)
    distance <- min(abs(i-11L),abs(i-12L))
    largest[bad] <- pmin(largest[bad],distance-1L)
    word <- paste0(word,ifelse(bad,"?",reconstructed))
    repair <- paste0(repair,ifelse(second=="G","C",first))
    opposite <- paste0(ifelse(first=="G","C",second),opposite)
  }
  # For all compatible flanks the direct lookup and independent
  # G-directed reconstruction must agree on both halves.
  for (n in c(3L,10L)) {
    take <- largest>=n
    part <- function(v) substr(v[take],11L-n,12L+n)
    stopifnot(all(part(word)==part(repair)),all(reverse_word(part(word))==part(opposite)))
  }
  list(kept=data.frame(row=which(good),left=as.integer(central_a[good]=="CG"),
     right=as.integer(central_b[good]=="CG"),original=repair,n_max=largest,plus_word=substr(word,8,15)),
     excluded=data.frame(row=which(!good),wrong_boundary=!boundary[!good],a=central_a[!good],b=central_b[!good]),
     nominal=c(sum(central_a=="CG"),sum(central_b=="CG")))
}
score_matrix <- function(words,scores) {
  i <- match(words,scores$plus_word)
  stopifnot(!anyNA(i))
  x <- as.matrix(scores[i,paste0("difference_",c("A","B","TM","D1"))])
  colnames(x) <- c("A","B","TM","D1")
  x
}
subsets <- function(x) {
  a <- x[,"A"]
  aligned <- sign(a)*x[,"TM"]
  list(all=rep(TRUE,length(a)),strong_A=abs(a)>=2,aligned=abs(a)>=1 & aligned>=.5,
       opposed=abs(a)>=1 & aligned<= -.5)
}
