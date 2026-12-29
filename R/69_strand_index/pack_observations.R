# 69_strand_index/pack_observations.R
# Count each event on its own strand, keeping mate and call identity.
# The historical packed arrays have a plus row immediately followed
# by a minus row and columns T (converted) then C (retained).
source("69_strand_index/strand_events.R")
paired_policies <- function(e) {
  r1 <- e$mate==1L
  r2 <- e$mate==2L
  list(r1=r1 & e$first_pair,r2=r2 & e$first_pair,r1_single=r1 & e$first_read,
       r2_single=r2 & e$first_read,r1_allpaired=r1 & e$insert>0L,
       r1_first=r1 & e$first_pair & e$block<8L,r1_last=r1 & e$first_pair & e$block>=8L)
}
event_counts <- function(obs,positions,use) {
  i <- match(obs$position[use],positions)
  if (anyNA(i)) stop("No reference dyad at ",obs$position[use][which(is.na(i))[1]])
  strand <- 2L*(i-1L)+obs$strand[use]
  bin <- 2L*strand+obs$retained[use]+1L
  values <- tabulate(bin,nbins=4L*length(positions))
  stopifnot(sum(values)==sum(use),max(values)<2^31)
  matrix(values,ncol=2,byrow=TRUE,dimnames=list(NULL,c("T","C")))
}
support_counts <- function(a) {
  n <- rowSums(a)
  data.frame(events=sum(n),n_C=sum(a[,2]),strands=sum(n>0),
             dyads=sum(colSums(matrix(n,2))>0),max_count=max(n))
}
# Reproduce both the old failed stop and the revised integer-size rule.
count_storage <- function(a) {
  highest <- max(a)
  stopifnot(highest<2^31)
  data.frame(highest,initial_ok=highest<65535L,storage_bits=if (highest<65535L) 16L else 32L)
}
summarize_events <- function(e) {
  data <- data.table::as.data.table(e)
  summary <- data[,.(hits=.N,n_C=sum(retained),paired=sum(insert>0L),kept=sum(first_pair),
                      kept_C=sum(retained[first_pair])),by=.(block,mate)]
  data.table::setorder(summary,block,mate)
  lengths <- data.frame(length=0:1000,n=tabulate(e$insert[e$first_pair]+1L,nbins=1001L))
  stopifnot(sum(lengths$n)==sum(summary$kept))
  list(blocks=as.data.frame(summary),lengths=lengths)
}
# A retained, no-threshold event stream allows a second, four-way
# comparison. The eligibility rule comes before first-occurrence
# selection. Earlier low-quality duplicates must not displace a
# later passing observation in the Q20 branch.
quality_policies <- function(e) {
  thresholds <- list(all=e$insert>0L,q20=e$insert>0L & e$phred>=20L,
          late=e$insert>0L & e$block>=4L,late_q20=e$insert>0L & e$block>=4L & e$phred>=20L)
  keys <- c("position","strand","mate","offset","insert")
  lapply(thresholds,function(x) {
    keep <- x
    keep[x] <- !duplicated(e[x,keys])
    keep
  })
}
