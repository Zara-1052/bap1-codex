# 53_sequence/window_groups.R
# Window membership travels with its screen. A 00 suffix means that
# selecting this window used no DNA pool from the age comparison.
source("53_sequence/word_grid.R")
source("shared/precision.R")
age_screens <- c("11","12","21","22")
age_arms <- c("gain","loss")
signal_flags <- c("k4","ring","both","neither","ac_loss","ac")
group_table <- function(masks) {
  data.frame(group=sub("..$","",names(masks)),split=substring(names(masks),nchar(names(masks))-1L))
}
# Follow the tabulated gene endpoint in the original sequence study.
# The alternative adds the final GTF base. An overlapping gene prevents
# membership even when it does not belong to the high or low fifth.
acetylation_tiles <- function(start,genes,add_end=0L) {
  end <- genes$end+add_end
  n <- findInterval(start+499L,sort(genes$start))-findInterval(start,sort(end))
  membership <- function(fifth) {
    in_set <- genes$fifth==fifth & end-genes$start>=500L
    starts <- sort(genes$start[in_set])
    stops <- sort(end[in_set]-499L)
    n==1L & findInterval(start,starts)>findInterval(start,stops)
  }
  list(P20_low00=membership(1L),P20_high00=membership(5L))
}
# Read the compact primary windows. Reconstruct the site-to-window
# index from coordinates at each use. All R indices here are one based.
word_population <- function(chr) {
  panel <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))
  grid <- read_words(chr)
  tile <- panel$windows
  index <- match(grid$pos %/% 500L*500L,tile$start)
  sub <- which(!is.na(index))
  region <- index[sub]
  stopifnot(all(tabulate(region,nrow(tile))==tile$n),all(grid$codes[sub]>=0L),
            all(grid$shifted[sub]>=0L),!is.unsorted(region))
  list(windows=tile,masks=panel$masks,grid=grid$pos,sub=sub,region=region,
       code=grid$codes[sub],shift=grid$shifted[sub],other_cg=grid$cg_at_shift[sub])
}
# Same ordered outcome layout for all within-window and strand models.
# Express percentages before subtraction to keep the small untyped term.
lab_channels <- c("total","M","H","untyped","depth")
lab_measurements <- function(chr,location) {
  d <- common_dyads(chr)
  stopifnot(identical(d$pos,location$grid))
  i <- location$sub
  n <- d$depth[i, ,drop=FALSE]
  t <- 100*d$counts$total[i, ,drop=FALSE]/n
  m <- 100*d$counts$mc[i, ,drop=FALSE]/n
  h <- 100*d$counts$hmc[i, ,drop=FALSE]/n
  u <- t-(m+h)
  stopifnot(min(u)> -1e-10)
  values <- matrix(0,nrow(n),ncol(n)*5L)
  for (k in 1:5) values[,seq(k,ncol(values),5L)] <- list(t,m,h,u,n)[[k]]
  colnames(values) <- as.vector(outer(lab_channels,0:15,paste0))
  values
}
