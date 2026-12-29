# 56_pilot/allocation_counts.R
# The orientation question concerns a draw with exactly one modified
# call. With a single call on each side the indicators are observed.
# Otherwise take products of marginals for independent draws.
source("56_pilot/shared_sides.R")
source("56_direction/within_word_odds.R")
allocation_rules <- c("both","opposed","Astrong","TMstrong","shift")
allocation_terms <- c("intercept","A","B","TM","D1")
allocation_bins <- c("all","exactly_one_each")
allocation_samples <- c(pilot_ids,"mutant_minus_control")
allocation_key <- c("coverage","group","screen","sample","class_name")
# Record observed positions and written motif rather than collapsing
# a word with its reverse complement. For adjusted fits retain the
# genomic order of the two strands, even for a negative A score.
allocation_sites <- function(panel,pilot,j,group,screen,coverage) {
  n <- pilot[,j,,"n"]
  keep <- panel_mask(panel,group,screen) & n[,1]>0 & n[,2]>0
  if (coverage=="exactly_one_each") keep <- keep & n[,1]==1 & n[,2]==1
  i <- which(keep)
  plus <- pilot[i,j,1,"m"]/n[i,1]
  minus <- pilot[i,j,2,"m"]/n[i,2]
  data.frame(site=i,chrom=panel$chrom[i],pos=panel$pos[i],word=panel$code[i],shift=panel$shift[i],
        plus,minus,plus_depth=n[i,1],minus_depth=n[i,2])
}
allocate_to_words <- function(sites,rule=NULL) {
  if (is.null(rule)) {
    orientation <- rep(1,nrow(sites))
    high <- (sites$plus*100)/100
    low <- (sites$minus*100)/100
    code <- sites$word
  } else {
    sites <- sites[rule$keep[sites$site],]
    orientation <- rule$sign[sites$site]
    high <- ifelse(orientation<0,sites$minus,sites$plus)
    low <- ifelse(orientation<0,sites$plus,sites$minus)
    code <- if (rule$shift) sites$shift else sites$word
  }
  pos <- high*(1-low)
  neg <- low*(1-high)
  one <- sites$plus_depth==1 & sites$minus_depth==1
  stopifnot(all(abs(orientation)==1),all((pos+neg)[one] %in% c(0,1)),all(abs(high-low-pos+neg)<1e-8))
  values <- cbind(n=rep(1,nrow(sites)),high_only=pos,low_only=neg,sum=high+low,gap=high-low)
  levels <- (sites$chrom-1L)*4096L+code
  cells <- rowsum(values,levels,reorder=FALSE)
  stopifnot(sum(cells[,"n"])==nrow(sites))
  list(site=sites$site,sign=orientation,cell=cells)
}
# Each column in the dense matrix holds a different chromosome's
# contribution. Empty words contribute zero. Keep the full sum separate.
allocation_totals <- function(cells) {
  i <- as.integer(rownames(cells))+1L
  m <- matrix(0,19L*4096L,ncol(cells))
  m[i,] <- cells
  dim(m) <- c(4096L,19L,ncol(cells))
  dimnames(m) <- list(NULL,autosomes,colnames(cells))
  full <- vapply(seq_len(ncol(cells)),function(k) rowSums(m[,,k]),numeric(4096L))
  colnames(full) <- colnames(cells)
  list(total=full,chrom=m)
}
allocation_omit <- function(tab,omit) if (omit==0) tab$total else tab$total-tab$chrom[,omit,]

# Solve weighted binomial score equations with one trial weight per
# expected discordance. The coefficient of A is expressed on log2 odds.
# The thresholds refer to support and curvature in the natural log fit.
fit_orientation <- function(design,cells,check=FALSE) {
  p <- cells[,"high_only"]
  q <- cells[,"low_only"]
  use <- p+q>0
  x <- design[use,,drop=FALSE]
  y <- p[use]
  mass <- (p+q)[use]
  if (sum(mass)<35 || min(sum(y),sum(q))<8 || qr(x)$rank<ncol(design))
    return("insufficient discordance for regression")
  b <- numeric(ncol(x))
  for (step in 1:60) {
    fitted <- plogis(as.numeric(x%*%b))
    score <- as.numeric(crossprod(x,y-mass*fitted))
    info <- crossprod(x,x*(mass*fitted*(1-fitted)))
    if (max(abs(score))<1e-10) break
    if (rcond(info)<1e-14) return("weak or ill-conditioned sign estimate")
    b <- b+as.numeric(solve(info,score))
  }
  if (max(abs(score))>=1e-6 || max(abs(b))>=10 || kappa(info,exact=TRUE)>1e5)
    return("weak or ill-conditioned sign estimate")
  if (check) {
    independent <- glm.fit(x,y/mass,weights=mass,family=quasibinomial(),
                          control=glm.control(epsilon=1e-11))
    stopifnot(independent$converged,max(abs(independent$coefficients-b))<1e-7)
  }
  setNames(b/log(2),colnames(x))
}
# The raw estimates use the same sites as the signed probabilities.
# For a successful comparison both signs must survive every omission.
allocation_rates <- function(tab) {
  if (!sum(tab$total[,"n"])) return("no observed sites")
  sums <- vapply(1:19,function(j) colSums(tab$chrom[,j,]),numeric(ncol(tab$total)))
  sums <- t(sums)
  colnames(sums) <- colnames(tab$total)
  by <- jack_totals(sums)
  stopifnot(max(abs(by["full",]-colSums(tab$total)))<1e-7)
  n <- by[,"n"]
  high_only <- by[,"high_only"]
  low_only <- by[,"low_only"]
  discordant <- high_only+low_only
  if (min(n)<20 || min(high_only,low_only)<=0) return("low support for a sign group")
  stopifnot(max(abs(high_only-low_only-by[,"gap"]))<1e-8)
  cbind(n,discordant_percent=100*discordant/n,fraction_favored_percent=100*high_only/discordant,
       gap_pp=100*by[,"gap"]/n,mean_T=50*by[,"sum"]/n,log2_odds=log2(high_only/low_only),high_only,low_only)
}
