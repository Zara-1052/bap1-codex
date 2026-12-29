# 68_odds/discordant_products.R
# Test a constant high-versus-low odds multiplier within each
# oriented word. Use different technical preparations across strands
# and different chromosomes across trajectories.
source("68_orientation/oriented_rates.R")
odds_tables <- "68_odds/tables"
odds_channels <- c("T_vs_C","H_vs_M","H_vs_nonH")
technical_roles <- c("high_rep1","high_rep2","both_reps")
columns <- expand.grid(tech=1:2,mouse=mouse_ids,channel=odds_channels,stringsAsFactors=FALSE)
word_classes <- function(profile) {
  x <- sequence_matrix(profile,0:4095,"strand")
  a <- x[,"A"]
  t <- x[,"TM"]
  list(A=list(use=abs(a)>=1,flip=a<0),TM=list(use=abs(t)>=1,flip=t<0),
       both=list(use=abs(a)>=1 & sign(a)*t>=.5,flip=a<0),
       opposed=list(use=abs(a)>=1 & sign(a)*t<= -.5,flip=a<0))
}

# On each reference side estimate the observed frequency of the two
# compared states. For H versus M a canonical C contributes to neither.
# All preparations satisfy the depth rule before we construct products.
strand_states <- function(raw,sample,side) {
  h <- raw[,sample,side,"H"]
  m <- raw[,sample,side,"M"]
  c <- raw[,sample,side,"C"]
  n <- h+m+c
  stopifnot(min(n)>=5)
  list(yes=cbind(h/n+m/n,h/n,h/n),no=cbind(c/n,m/n,1-h/n))
}
discordant_calls <- function(raw) {
  p <- q <- matrix(0,nrow(raw),nrow(columns))
  for (mouse in 1:2) for (tech in 1:2) {
    first <- 2L*(mouse-1L)
    plus <- strand_states(raw,first+tech,"plus")
    minus <- strand_states(raw,first+3L-tech,"minus")
    j <- which(columns$tech==tech & columns$mouse==mouse_ids[mouse])
    p[,j] <- plus$yes*minus$no
    q[,j] <- plus$no*minus$yes
  }
  list(p=p,q=q)
}

# Keep only words shared by both arms. The rows in each block follow
# word, chromosome, then arm. Missing cells carry zero mass.
shared_word_totals <- function(word,loss,chrom,values,chromosomes=19L) {
  common <- sort(intersect(word[!loss],word[loss]))
  n <- length(common)
  index <- match(word,common)
  inside <- which(!is.na(index))
  stopifnot(n>0)
  cell <- index[inside]+n*(chrom[inside]-1L)
  sites <- tabulate(cell[!loss[inside]],n*chromosomes)
  gain <- matrix(as.numeric(sites),n,chromosomes)
  lost <- matrix(as.numeric(tabulate(cell[loss[inside]],n*chromosomes)),n,chromosomes)
  stopifnot(sum(gain)==sum(!loss[inside]),sum(lost)==sum(loss[inside]))
  add_arm <- function(arm,x) {
    rows <- which(loss[inside]==arm)
    z <- grouped_totals(cell[rows],x[inside[rows],,drop=FALSE],n*chromosomes)
    dim(z) <- c(n,chromosomes,nrow(columns))
    aperm(z,c(1,3,2))
  }
  pg <- add_arm(FALSE,values$p)
  qg <- add_arm(FALSE,values$q)
  pl <- add_arm(TRUE,values$p)
  ql <- add_arm(TRUE,values$q)
  sums <- list(pg=rowSums(pg,dims=2L),qg=rowSums(qg,dims=2L),
               pl=rowSums(pl,dims=2L),ql=rowSums(ql,dims=2L))
  same <- list(p=rowSums(pg*ql,dims=2L),q=rowSums(qg*pl,dims=2L),n=rowSums(gain*lost))
  list(word=common,ng=gain,nl=lost,pg=pg,qg=qg,pl=pl,ql=ql,sums=sums,same=same)
}

# A product of totals includes same-chromosome pairs. Remove them
# exactly. When a chromosome is omitted its own same-chromosome
# product is already absent and must not be subtracted a second time.
different_chromosomes <- function(cells,omit,classes) {
  omit_set <- if (omit==0L) integer() else omit
  use <- setdiff(seq_len(ncol(cells$ng)),omit_set)
  gain <- rowSums(cells$ng[,use,drop=FALSE])
  loss <- rowSums(cells$nl[,use,drop=FALSE])
  pairs <- gain*loss-cells$same$n
  if (omit!=0L) pairs <- pairs+cells$ng[,omit]*cells$nl[,omit]
  product <- function(x,y,same) {
    a <- cells$sums[[x]]
    b <- cells$sums[[y]]
    if (omit==0L) return(a*b-same)
    u <- cells[[x]][,,omit]
    v <- cells[[y]][,,omit]
    (a-u)*(b-v)-same+u*v
  }
  p <- product("pg","ql",cells$same$p)
  q <- product("qg","pl",cells$same$q)
  stopifnot(min(pairs)>=0,min(p,q)> -1e-7)
  common <- pmin(gain,loss)*(pairs>0)
  w <- ratio_or_zero(common,pairs)
  k <- cells$word%%4096L+1L
  # If minus is preferred, exchange P with Q and reverse the
  # preparation assignment so that the high strand keeps its label.
  swap <- seq_len(nrow(columns))+ifelse(columns$tech==1,1L,-1L)
  summaries <- list()
  for (label in names(classes)) {
    i <- which(classes[[label]]$use[k] & common>0)
    if (!length(i)) stop("No cross-chromosome support for ",label," after omitting ",omit)
    flip <- classes[[label]]$flip[k[i]]
    top <- p[i,,drop=FALSE]
    bottom <- q[i,,drop=FALSE]
    top[flip,] <- q[i[flip],swap,drop=FALSE]
    bottom[flip,] <- p[i[flip],swap,drop=FALSE]
    numerator <- colSums(w[i]*top)
    denominator <- colSums(w[i]*bottom)
    stopifnot(min(numerator,denominator)>0)
    # The combined result is a ratio of sums across technical roles.
    # First average the two numerators, then the two denominators.
    combine <- function(z) as.vector(rbind(z[columns$tech==1L],z[columns$tech==2L],
                                (z[columns$tech==1L]+z[columns$tech==2L])/2))
    a <- combine(numerator)
    b <- combine(denominator)
    summaries[[label]] <- data.frame(omit,group=label,sample=rep(rep(mouse_ids,each=3L),3L),
         channel=rep(odds_channels,each=6L),role=technical_roles,shared_words=length(i),
         count_gain=sum(gain[i]),count_loss=sum(loss[i]),matched=sum(common[i]),
         cross_pairs=sum(pairs[i]),numerator=a,denominator=b,ratio=a/b)
  }
  dplyr::bind_rows(summaries)
}
