# 56_strand_audit/score_designs.R
# In this review, one SD refers to the full difference between
# oriented scores over all 4,096 words. Chapter 56pi instead reports
# per SD of a single oriented profile. Preserve both scales.
source("56_strand_audit/strand_groups.R")
features <- c("A","B","TM","D1")
definitions <- list(A="A",D1="D1",joint=features,bases=features,central=c("A","B"))
population_sd <- function(x) sqrt(mean((x-mean(x))^2))
motif_design <- function(profile) {
  words <- profile$words
  opposite <- profile$complement+1L
  raw <- profile$profiles["forward",,features]-profile$profiles["reverse",,features]
  scales <- apply(raw,2,population_sd)
  standardized <- sweep(raw,2,scales,"/")
  # The fourth letter T is implicit. Each column describes the
  # named base at a position on the plus strand minus the corresponding
  # position of the reverse complement, ordered in the 5' direction.
  controls <- list()
  for (j in 1:3) for (letter in c("A","C","G")) {
    being <- substr(words,j,j)==letter
    controls[[paste0("left",j,"_",letter)]] <- as.integer(being)-as.integer(being[opposite])
  }
  positions <- do.call(cbind,controls)
  middle <- (0:4095%/%4L)%%256L+1L
  stopifnot(identical(as.integer(middle),as.integer(factor(substr(words,2,7)))))
  for (k in c("TM","D1")) stopifnot(max(tapply(standardized[,k],middle,function(x) diff(range(x))))<1e-10)
  list(raw=raw,scales=scales,x=standardized,positions=positions,middle=middle,
       words=words,opposite=opposite,risk=profile$risk)
}
# Center the two DNMT3 predictors within each exact 6-mer when
# conditioning on the central sequence. The other two are constant.
weighted_design <- function(motifs,weight,model) {
  x <- motifs$x[,definitions[[model]],drop=FALSE]
  if (model=="bases") x <- cbind(x,motifs$positions)
  if (model=="central") {
    groups <- motifs$middle
    mass <- as.vector(rowsum(weight,groups,reorder=TRUE))
    mean <- rowsum(x*weight,groups,reorder=TRUE)/replace(mass,mass==0,1)
    x <- x-mean[groups,,drop=FALSE]
  }
  cbind(intercept=1,x)
}
# Quantify collinearity on the actual distribution of written words.
# Remaining SD is conditional on the inner sequence and the other
# varying score. The zero for TM or D1 here is structural.
diagnose_scores <- function(motifs,w,label) {
  centered_cov <- function(x) {
    centered <- sweep(x,2,colSums(x*w)/sum(w),"-")
    crossprod(w*centered,centered)/sum(w)
  }
  cov <- centered_cov(weighted_design(motifs,w,"bases")[,-1])
  corr <- cov2cor(cov)
  v <- diag(solve(corr[features,features]))
  complete <- diag(solve(corr))[features]
  partial <- centered_cov(weighted_design(motifs,w,"central")[,-1])
  remaining <- c(sqrt(1/diag(solve(partial))),0,0)
  data.frame(panel=label,score=features,SD=sqrt(diag(cov))[features],VIF=v,VIF_bases=complete,
        remaining_sd_6mer_plus_other=remaining,corr[features,features],row.names=NULL,check.names=FALSE)
}
