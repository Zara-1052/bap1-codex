# 68_pairs/call_background.R
# Build independent background labels from the adult laboratory
# controls, retaining separate mouse and strand measurements.
source("68_pairs/direct_pairs.R")
observation_names <- c("T","M","H","fail","nocall","different","deletion","depth")
observations <- c("T","M","H","failed","no_call","different","deleted","valid")
# Each incoming row is one CpG. For each word, sum every measurement
# within each of six T bands and two H backgrounds. Keep empty strata.
grouped_totals <- function(key,x,n) {
  values <- matrix(0,n,ncol(x),dimnames=list(NULL,colnames(x)))
  if (length(key)) values[unique(key),] <- rowsum(x,key,reorder=FALSE)
  values
}
background_counts <- function(chr) {
  d <- linked_chrom(chr)
  i <- which(usable_sites(d$region,d$minimum>=5L))
  code <- d$words[i]
  pools <- 9:12
  t <- d$lab[i,pools,"total"]
  h <- d$lab[i,pools,"H"]
  depth <- t+d$lab[i,pools,"C"]
  stopifnot(all(depth>0))
  # Add in sample order. This matters at exactly 3%, 20% and 70%.
  mean_rate <- function(x) (x[,1]+x[,2]+x[,3]+x[,4])/4
  total <- mean_rate(t/depth)
  hm <- mean_rate(h/depth)
  high <- total>=.70 & hm>=.20
  low <- total>=.70 & hm<=.03
  scarce <- total<=.03
  band <- pmin(5L,pmax(0L,floor(round(total*20,10))-14L))
  keep <- low | high
  stopifnot(!any(low & high),!any(keep & scarce))
  key <- 1L+2L*(6L*code+band)+as.integer(high)
  # Explicitly keep percentage points separate from valid depth.
  y <- cbind(n=1,lab_T=100*total,lab_H=100*hm)
  for (mouse in mouse_ids) {
    levels <- observed_strands(d$raw,i,mouse)
    for (side in c("plus","minus")) {
      x <- levels[[side]][,observations]
      x[,1:7] <- 100*x[,1:7]
      colnames(x) <- paste(mouse,side,observation_names,sep="_")
      y <- cbind(y,x)
    }
  }
  cells <- grouped_totals(key[keep],y[keep,],4096*6*2)
  dim(cells) <- c(2L,6L,4096L,ncol(y))
  cells <- aperm(cells,c(3,2,1,4))
  dimnames(cells) <- list(NULL,as.character(seq(70,95,5)),c("lowH","highH"),colnames(y))
  low_t <- grouped_totals(code[scarce]+1L,y[scarce,],4096L)
  all <- grouped_totals(code+1L,y,4096L)
  cat(chr,sum(high),"high H,",sum(low),"low H,",sum(scarce),"low T\n")
  list(cells=cells,lowT=low_t,all_sites=all)
}
